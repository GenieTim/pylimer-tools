#include "MetalNormalModeSolver.h"
#include "../utils/MetalContext.h"
#include "../utils/utilityMacros.h"

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace pylimer_tools::calc {

static const char* metalShaders = R"(
#include <metal_stdlib>
using namespace metal;

// All kernels are templates over the lane type T, which holds one entry per
// simultaneously processed vector: float (B=1), float4 (B=4), Float8 (B=8).

struct Float8 {
    float4 lo;
    float4 hi;

    Float8() = default;
    Float8() threadgroup = default;
    explicit Float8(float v) : lo(v), hi(v) {}
    Float8(float4 l, float4 h) : lo(l), hi(h) {}
};

inline Float8 operator+(Float8 a, Float8 b) { return Float8(a.lo + b.lo, a.hi + b.hi); }
inline Float8 operator-(Float8 a, Float8 b) { return Float8(a.lo - b.lo, a.hi - b.hi); }
inline Float8 operator*(Float8 a, Float8 b) { return Float8(a.lo * b.lo, a.hi * b.hi); }
inline Float8 operator*(float a, Float8 b) { return Float8(a * b.lo, a * b.hi); }
inline Float8 operator/(Float8 a, float b) { return Float8(a.lo / b, a.hi / b); }
inline thread Float8& operator+=(thread Float8& a, Float8 b) { return a = a + b; }
inline thread Float8& operator-=(thread Float8& a, Float8 b) { return a = a - b; }

inline float lane_simd_sum(float v) { return simd_sum(v); }
inline float4 lane_simd_sum(float4 v) { return simd_sum(v); }
inline Float8 lane_simd_sum(Float8 v) { return Float8(simd_sum(v.lo), simd_sum(v.hi)); }

template <typename T>
inline T sqrt_nonneg(T v) { return sqrt(max(v, T(0.0f))); }
inline Float8 sqrt_nonneg(Float8 v) { return Float8(sqrt_nonneg(v.lo), sqrt_nonneg(v.hi)); }

template <typename T>
inline T inverse_or_zero(T b, float tol) { return select(T(0.0f), 1.0f / b, b > T(tol)); }
inline Float8 inverse_or_zero(Float8 b, float tol) { return Float8(inverse_or_zero(b.lo, tol), inverse_or_zero(b.hi, tol)); }

// MARK: - Two-level simd_sum reduction helper

template <typename T>
inline T tg_reduce_sum(
    T val,
    threadgroup T* shared,
    uint simd_lane_id,
    uint simd_group_id,
    uint num_simd_groups,
    uint simd_width)
{
    val = lane_simd_sum(val);
    if (simd_lane_id == 0) {
        shared[simd_group_id] = val;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    T total = T(0.0f);
    if (simd_group_id == 0) {
        for (uint i = simd_lane_id; i < num_simd_groups; i += simd_width) {
            total += shared[i];
        }
        total = lane_simd_sum(total);
    }
    return total;
}

// (A x)_row = sum_j a_ij (x_j - x_i) + (sum_j a_ij) x_i, which keeps constant
// vectors in the null space of rows with zero row sum also in float32
template <typename T>
inline T csr_row_product(
    device const uint* row_ptrs,
    device const uint* col_indices,
    device const float* values,
    device const float* row_sums,
    device const T* x,
    uint row)
{
    const uint end = row_ptrs[row + 1];
    const T xi = x[row];
    T y = row_sums[row] * xi;
    for (uint k = row_ptrs[row]; k < end; ++k) {
        y += values[k] * (x[col_indices[k]] - xi);
    }
    return y;
}

// MARK: - KPM (Kernel Polynomial Method) Kernels

template <typename T>
[[kernel]] void kpm_step_first(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const T* u0 [[buffer(3)]],
    device T* u1 [[buffer(4)]],
    constant float& c [[buffer(5)]],
    constant float& w [[buffer(6)]],
    constant uint& n [[buffer(7)]],
    device const float* row_sums [[buffer(8)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    const T y = csr_row_product(row_ptrs, col_indices, values, row_sums, u0, row);
    u1[row] = (y - c * u0[row]) / w;
}

template <typename T>
[[kernel]] void kpm_step_recurrence(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const T* u_curr [[buffer(3)]],
    device const T* u_prev [[buffer(4)]],
    device T* u_next [[buffer(5)]],
    constant float& c [[buffer(6)]],
    constant float& w [[buffer(7)]],
    constant uint& n [[buffer(8)]],
    device const float* row_sums [[buffer(9)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    const T y = csr_row_product(row_ptrs, col_indices, values, row_sums, u_curr, row);
    u_next[row] = (2.0f / w) * (y - c * u_curr[row]) - u_prev[row];
}

template <typename T>
[[kernel]] void kpm_dot(
    device const T* v [[buffer(0)]],
    device const T* u [[buffer(1)]],
    device T* partialSums [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup T shared[32];
    T val = T(0.0f);
    if (gid < n) {
        val = v[gid] * u[gid];
    }
    const T total = tg_reduce_sum(
        val, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        partialSums[tg_id] = total;
    }
}

template <typename T>
[[kernel]] void kpm_dot_pair(
    device const T* a [[buffer(0)]],
    device const T* b [[buffer(1)]],
    device T* partialSelf [[buffer(2)]],
    device T* partialCross [[buffer(3)]],
    constant uint& n [[buffer(4)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup T sharedSelf[32];
    threadgroup T sharedCross[32];
    T va = T(0.0f);
    T vb = T(0.0f);
    if (gid < n) {
        va = a[gid];
        vb = b[gid];
    }
    const T totalSelf = tg_reduce_sum(
        va * va, sharedSelf, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    const T totalCross = tg_reduce_sum(
        va * vb, sharedCross, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        partialSelf[tg_id] = totalSelf;
        partialCross[tg_id] = totalCross;
    }
}

// MARK: - SLQ (Lanczos) Kernels

template <typename T>
[[kernel]] void slq_spmm_sub(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const T* q_curr [[buffer(3)]],
    device const T* q_prev [[buffer(4)]],
    device T* w [[buffer(5)]],
    device const T* beta_prev [[buffer(6)]],
    constant uint& n [[buffer(7)]],
    constant uint& has_prev [[buffer(8)]],
    device const float* row_sums [[buffer(9)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    T y = csr_row_product(row_ptrs, col_indices, values, row_sums, q_curr, row);
    if (has_prev != 0) {
        y -= beta_prev[0] * q_prev[row];
    }
    w[row] = y;
}

// Sum of the per-threadgroup partial sums
template <typename T>
inline T reduce_partials(
    device const T* partialSums,
    uint num_tgs,
    threadgroup T* shared,
    uint tid,
    uint tg_size,
    uint simd_lane_id,
    uint simd_group_id,
    uint num_simd_groups,
    uint simd_width)
{
    T sum = T(0.0f);
    for (uint i = tid; i < num_tgs; i += tg_size) {
        sum += partialSums[i];
    }
    return tg_reduce_sum(
        sum, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
}

template <typename T>
[[kernel]] void reduce_sum(
    device const T* partialSums [[buffer(0)]],
    device T* alphaOut [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup T shared[32];
    const T total = reduce_partials(
        partialSums, num_tgs, shared, tid, tg_size,
        simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        alphaOut[0] = total;
    }
}

template <typename T>
[[kernel]] void slq_axpy_norm2(
    device const T* q_curr [[buffer(0)]],
    device T* w [[buffer(1)]],
    device const T* alpha [[buffer(2)]],
    device T* partialSums [[buffer(3)]],
    constant uint& n [[buffer(4)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup T shared[32];
    T val2 = T(0.0f);
    if (gid < n) {
        const T wi = w[gid] - alpha[0] * q_curr[gid];
        w[gid] = wi;
        val2 = wi * wi;
    }
    const T total = tg_reduce_sum(
        val2, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        partialSums[tg_id] = total;
    }
}

template <typename T>
[[kernel]] void slq_reduce_beta_inv(
    device const T* partialSums [[buffer(0)]],
    device T* betaOut [[buffer(1)]],
    device T* invBetaOut [[buffer(2)]],
    constant uint& num_tgs [[buffer(3)]],
    constant float& breakdown [[buffer(4)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup T shared[32];
    const T total = reduce_partials(
        partialSums, num_tgs, shared, tid, tg_size,
        simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        const T b = sqrt_nonneg(total);
        betaOut[0] = b;
        invBetaOut[0] = inverse_or_zero(b, breakdown);
    }
}

template <typename T>
[[kernel]] void slq_scale_next(
    device const T* w [[buffer(0)]],
    device T* q_next [[buffer(1)]],
    device const T* invBeta [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    q_next[row] = w[row] * invBeta[0];
}

// MARK: - Explicit instantiations (host names: <kernel>[_b4|_b8])

#define INSTANTIATE_KERNEL(name, suffix, T) \
    template [[host_name(#name suffix)]] [[kernel]] decltype(name<T>) name<T>;

#define INSTANTIATE_BATCH(suffix, T) \
    INSTANTIATE_KERNEL(kpm_step_first, suffix, T) \
    INSTANTIATE_KERNEL(kpm_step_recurrence, suffix, T) \
    INSTANTIATE_KERNEL(kpm_dot, suffix, T) \
    INSTANTIATE_KERNEL(kpm_dot_pair, suffix, T) \
    INSTANTIATE_KERNEL(slq_spmm_sub, suffix, T) \
    INSTANTIATE_KERNEL(reduce_sum, suffix, T) \
    INSTANTIATE_KERNEL(slq_axpy_norm2, suffix, T) \
    INSTANTIATE_KERNEL(slq_reduce_beta_inv, suffix, T) \
    INSTANTIATE_KERNEL(slq_scale_next, suffix, T)

INSTANTIATE_BATCH("", float)
INSTANTIATE_BATCH("_b4", float4)
INSTANTIATE_BATCH("_b8", Float8)
)";

namespace {

  /** Number of vectors processed simultaneously by one set of kernels. */
  enum class BatchWidth : size_t
  {
    SINGLE = 1,
    QUAD = 4,
    OCT = 8
  };

  /** The compiled kernels of one batch width. */
  struct BatchPipelines
  {
    BatchWidth width = BatchWidth::SINGLE;

    id<MTLComputePipelineState> kpmFirst = nil;
    id<MTLComputePipelineState> kpmRec = nil;
    id<MTLComputePipelineState> kpmDot = nil;
    id<MTLComputePipelineState> kpmDotPair = nil;

    id<MTLComputePipelineState> slqSpmmSub = nil;
    id<MTLComputePipelineState> reduceSum = nil;
    id<MTLComputePipelineState> slqAxpyNorm2 = nil;
    id<MTLComputePipelineState> slqReduceBetaInv = nil;
    id<MTLComputePipelineState> slqScaleNext = nil;

    size_t laneCount() const { return static_cast<size_t>(width); }

    bool hasKpm() const
    {
      return kpmFirst && kpmRec && kpmDot && kpmDotPair && reduceSum;
    }

    bool hasSlq() const
    {
      return kpmDot && slqSpmmSub && reduceSum && slqAxpyNorm2 &&
             slqReduceBetaInv && slqScaleNext;
    }
  };

} // namespace

class MetalBackend
{
public:
  static MetalBackend& instance()
  {
    static MetalBackend backend;
    return backend;
  }

  bool isAvailable() const { return available; }
  id<MTLDevice> getDevice() const { return device; }
  id<MTLCommandQueue> getQueue() const { return queue; }

  /** Kernel sets ordered from widest to narrowest (SINGLE is last). */
  const std::array<BatchPipelines, 3>& getBatches() const { return batches; }

private:
  bool available = false;
  id<MTLDevice> device = nil;
  id<MTLCommandQueue> queue = nil;
  std::array<BatchPipelines, 3> batches;

  static id<MTLComputePipelineState> makePipe(id<MTLDevice> dev,
                                              id<MTLLibrary> lib,
                                              NSString* name)
  {
    NSError* error = nil;
    id<MTLFunction> fn = [lib newFunctionWithName:name];
    if (!fn) {
      return nil;
    }
    return [dev newComputePipelineStateWithFunction:fn error:&error];
  }

  static BatchPipelines makeBatch(id<MTLDevice> dev,
                                  id<MTLLibrary> lib,
                                  const BatchWidth width,
                                  NSString* suffix)
  {
    const auto make = [&](NSString* name) {
      return makePipe(dev, lib, [name stringByAppendingString:suffix]);
    };
    BatchPipelines batch;
    batch.width = width;
    batch.kpmFirst = make(@"kpm_step_first");
    batch.kpmRec = make(@"kpm_step_recurrence");
    batch.kpmDot = make(@"kpm_dot");
    batch.kpmDotPair = make(@"kpm_dot_pair");
    batch.slqSpmmSub = make(@"slq_spmm_sub");
    batch.reduceSum = make(@"reduce_sum");
    batch.slqAxpyNorm2 = make(@"slq_axpy_norm2");
    batch.slqReduceBetaInv = make(@"slq_reduce_beta_inv");
    batch.slqScaleNext = make(@"slq_scale_next");
    return batch;
  }

  MetalBackend()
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
        newLibraryWithSource:[NSString stringWithUTF8String:metalShaders]
                     options:nil
                       error:&error];
      if (!library) {
        std::cerr << "Failed to compile Metal shaders: " <<
          [[error localizedDescription] UTF8String] << std::endl;
        return;
      }

      batches = { makeBatch(device, library, BatchWidth::OCT, @"_b8"),
                  makeBatch(device, library, BatchWidth::QUAD, @"_b4"),
                  makeBatch(device, library, BatchWidth::SINGLE, @"") };

      // the single-vector kernels are the fallback and hence mandatory
      available = batches.back().hasKpm() && batches.back().hasSlq();
    }
  }
};

bool
isMetalAvailable()
{
  return MetalBackend::instance().isAvailable();
}

namespace {

  constexpr uint32_t kThreadgroupSize = 256;
  /**
   * Work (rows times vectors) encoded into one command buffer, which keeps each
   * command buffer well below the GPU watchdog limit.
   */
  constexpr size_t kRowLanesPerCommandBuffer = 250'000'000;
  constexpr size_t kMaxStepsPerCommandBuffer = 64;

  size_t stepsPerCommandBuffer(const size_t n, const size_t laneCount)
  {
    return std::clamp<size_t>(
      kRowLanesPerCommandBuffer / (n * laneCount), 1, kMaxStepsPerCommandBuffer);
  }

  id<MTLBuffer> makeBuffer(id<MTLDevice> device, const size_t bytes)
  {
    id<MTLBuffer> buffer =
      [device newBufferWithLength:bytes options:MTLResourceStorageModeShared];
    RUNTIME_EXP_IFN(buffer != nil,
                    "Failed to allocate a Metal buffer of " +
                      std::to_string(bytes) + " bytes");
    return buffer;
  }

  void commitAndWait(id<MTLCommandBuffer> cmd)
  {
    [cmd commit];
    [cmd waitUntilCompleted];
    RUNTIME_EXP_IFN(cmd.status == MTLCommandBufferStatusCompleted,
                    std::string("Metal command buffer failed: ") +
                      (cmd.error != nil
                         ? [[cmd.error localizedDescription] UTF8String]
                         : "unknown error"));
  }

  /** The (symmetric) matrix in float32 CSR form on the GPU. */
  struct CsrBuffers
  {
    id<MTLBuffer> rowPtr = nil;
    id<MTLBuffer> colIdx = nil;
    id<MTLBuffer> values = nil;
    id<MTLBuffer> rowSums = nil;

    CsrBuffers(id<MTLDevice> device, const Eigen::SparseMatrix<double>& mat)
    {
      const size_t n = static_cast<size_t>(mat.rows());
      const size_t nnz = static_cast<size_t>(mat.nonZeros());
      INVALIDARG_EXP_IFN(mat.isCompressed(), "Matrix must be compressed");
      rowPtr = makeBuffer(device, sizeof(uint32_t) * (n + 1));
      colIdx = makeBuffer(device, sizeof(uint32_t) * std::max<size_t>(nnz, 1));
      values = makeBuffer(device, sizeof(float) * std::max<size_t>(nnz, 1));
      rowSums = makeBuffer(device, sizeof(float) * n);

      uint32_t* rowPtrMem = static_cast<uint32_t*>([rowPtr contents]);
      uint32_t* colIdxMem = static_cast<uint32_t*>([colIdx contents]);
      float* valuesMem = static_cast<float*>([values contents]);
      float* rowSumsMem = static_cast<float*>([rowSums contents]);
      for (size_t i = 0; i <= n; ++i) {
        rowPtrMem[i] = static_cast<uint32_t>(mat.outerIndexPtr()[i]);
      }
      for (size_t i = 0; i < nnz; ++i) {
        colIdxMem[i] = static_cast<uint32_t>(mat.innerIndexPtr()[i]);
        valuesMem[i] = static_cast<float>(mat.valuePtr()[i]);
      }
      for (size_t i = 0; i < n; ++i) {
        double sum = 0.0;
        double absSum = 0.0;
        for (Eigen::SparseMatrix<double>::InnerIterator it(
               mat, static_cast<Eigen::Index>(i));
             it;
             ++it) {
          sum += it.value();
          absSum += std::abs(it.value());
        }
        rowSumsMem[i] = (std::abs(sum) <= ZERO_ROW_SUM_TOLERANCE * absSum)
                          ? 0.0f
                          : static_cast<float>(sum);
      }
    }

    void bind(id<MTLComputeCommandEncoder> enc,
              const NSUInteger rowSumsIndex) const
    {
      [enc setBuffer:rowPtr offset:0 atIndex:0];
      [enc setBuffer:colIdx offset:0 atIndex:1];
      [enc setBuffer:values offset:0 atIndex:2];
      [enc setBuffer:rowSums offset:0 atIndex:rowSumsIndex];
    }
  };

  void dispatchRows(id<MTLComputeCommandEncoder> enc, const uint32_t n)
  {
    [enc dispatchThreads:MTLSizeMake(n, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(n, kThreadgroupSize), 1, 1)];
  }

  void dispatchGroups(id<MTLComputeCommandEncoder> enc, const uint32_t numTgs)
  {
    [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
  }

  /** Sums the per-threadgroup partial sums into `out` at `outOffset`. */
  void encodeReduction(id<MTLComputeCommandEncoder> enc,
                       const BatchPipelines& batch,
                       id<MTLBuffer> partials,
                       const NSUInteger partialsOffset,
                       id<MTLBuffer> out,
                       const NSUInteger outOffset,
                       const uint32_t numTgs)
  {
    [enc setComputePipelineState:batch.reduceSum];
    [enc setBuffer:partials offset:partialsOffset atIndex:0];
    [enc setBuffer:out offset:outOffset atIndex:1];
    [enc setBytes:&numTgs length:sizeof(uint32_t) atIndex:2];
    dispatchGroups(enc, 1);
  }

  /**
   * @brief Runs the Chebyshev recurrence for one batch of vectors in `bufU[0]`,
   * writing <u_k, u_k> and <u_k, u_{k+1}> per vector to slot 2k and 2k+1 of
   * `bufDots`.
   */
  void runKpmBatch(id<MTLCommandQueue> queue,
                   const BatchPipelines& batch,
                   const CsrBuffers& csr,
                   const std::array<id<MTLBuffer>, 3>& bufU,
                   id<MTLBuffer> bufPartials,
                   id<MTLBuffer> bufDots,
                   const float cVal,
                   const float wVal,
                   const uint32_t n,
                   const uint32_t numTgs,
                   const size_t numMoments)
  {
    const NSUInteger laneStride = batch.laneCount() * sizeof(float);
    const NSUInteger partialStride =
      static_cast<NSUInteger>(numTgs) * laneStride;
    const size_t chunk = stepsPerCommandBuffer(n, batch.laneCount());

    int prevIdx = 0;
    int currIdx = 1;
    int nextIdx = 2;

    // k = 0 yields <u0, u0> and <u0, u1>
    size_t k = 0;
    do {
      @autoreleasepool {
        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        for (size_t step = 0; step < chunk && 2 * k < std::max<size_t>(
                                                        numMoments, 1);
             ++step, ++k) {
          if (2 * k + 1 >= numMoments) {
            const int idx = (k == 0) ? 0 : currIdx;
            [enc setComputePipelineState:batch.kpmDot];
            [enc setBuffer:bufU[idx] offset:0 atIndex:0];
            [enc setBuffer:bufU[idx] offset:0 atIndex:1];
            [enc setBuffer:bufPartials offset:0 atIndex:2];
            [enc setBytes:&n length:sizeof(uint32_t) atIndex:3];
            dispatchGroups(enc, numTgs);
            encodeReduction(enc,
                            batch,
                            bufPartials,
                            0,
                            bufDots,
                            2 * k * laneStride,
                            numTgs);
            continue;
          }

          int selfIdx = 0;
          int otherIdx = 1;
          if (k == 0) {
            // u1 = (A * u0 - c * u0) / w
            [enc setComputePipelineState:batch.kpmFirst];
            csr.bind(enc, 8);
            [enc setBuffer:bufU[0] offset:0 atIndex:3];
            [enc setBuffer:bufU[1] offset:0 atIndex:4];
            [enc setBytes:&cVal length:sizeof(float) atIndex:5];
            [enc setBytes:&wVal length:sizeof(float) atIndex:6];
            [enc setBytes:&n length:sizeof(uint32_t) atIndex:7];
            dispatchRows(enc, n);
          } else {
            [enc setComputePipelineState:batch.kpmRec];
            csr.bind(enc, 9);
            [enc setBuffer:bufU[currIdx] offset:0 atIndex:3];
            [enc setBuffer:bufU[prevIdx] offset:0 atIndex:4];
            [enc setBuffer:bufU[nextIdx] offset:0 atIndex:5];
            [enc setBytes:&cVal length:sizeof(float) atIndex:6];
            [enc setBytes:&wVal length:sizeof(float) atIndex:7];
            [enc setBytes:&n length:sizeof(uint32_t) atIndex:8];
            dispatchRows(enc, n);
            selfIdx = currIdx;
            otherIdx = nextIdx;
          }

          [enc setComputePipelineState:batch.kpmDotPair];
          [enc setBuffer:bufU[selfIdx] offset:0 atIndex:0];
          [enc setBuffer:bufU[otherIdx] offset:0 atIndex:1];
          [enc setBuffer:bufPartials offset:0 atIndex:2];
          [enc setBuffer:bufPartials offset:partialStride atIndex:3];
          [enc setBytes:&n length:sizeof(uint32_t) atIndex:4];
          dispatchGroups(enc, numTgs);
          encodeReduction(enc,
                          batch,
                          bufPartials,
                          0,
                          bufDots,
                          2 * k * laneStride,
                          numTgs);
          encodeReduction(enc,
                          batch,
                          bufPartials,
                          partialStride,
                          bufDots,
                          (2 * k + 1) * laneStride,
                          numTgs);

          if (k > 0) {
            const int tmp = prevIdx;
            prevIdx = currIdx;
            currIdx = nextIdx;
            nextIdx = tmp;
          }
        }
        [enc endEncoding];
        commitAndWait(cmd);
      }
    } while (2 * k < numMoments);
  }

  void accumulateBatchMoments(const float* dots,
                              const size_t numMoments,
                              const size_t laneCount,
                              Eigen::VectorXd& avgMoments)
  {
    for (size_t b = 0; b < laneCount; ++b) {
      const double mu0 = static_cast<double>(dots[b]);
      avgMoments[0] += mu0;
      if (numMoments == 1) {
        continue;
      }
      const double mu1 = static_cast<double>(dots[laneCount + b]);
      avgMoments[1] += mu1;
      for (size_t m = 2; m < numMoments; ++m) {
        avgMoments[static_cast<Eigen::Index>(m)] +=
          2.0 * static_cast<double>(dots[m * laneCount + b]) -
          ((m % 2 == 0) ? mu0 : mu1);
      }
    }
  }

} // namespace

Eigen::VectorXd
computeChebyshevMomentsKPMMetal(const Eigen::SparseMatrix<double>& mat,
                                const size_t numMoments,
                                const size_t numRandomVectors,
                                const StartVectorGenerator& makeStartVector,
                                const double c,
                                const double w,
                                const size_t batchSize)
{
  const Eigen::Index n = mat.rows();
  if (n == 0 || numMoments == 0) {
    return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numMoments));
  }

  MetalBackend& backend = MetalBackend::instance();
  RUNTIME_EXP_IFN(backend.isAvailable(),
                  "Metal GPU backend is not available on this device");

  @autoreleasepool {
    id<MTLDevice> device = backend.getDevice();
    const CsrBuffers csr(device, mat);

    const uint32_t N = static_cast<uint32_t>(n);
    const uint32_t numTgs = (N + kThreadgroupSize - 1) / kThreadgroupSize;

    Eigen::VectorXd avgMoments =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numMoments));
    Eigen::VectorXd start(n);

    size_t vectorsProcessed = 0;
    for (const BatchPipelines& batch : backend.getBatches()) {
      const size_t laneCount = batch.laneCount();
      const bool isSingle = batch.width == BatchWidth::SINGLE;
      if (!isSingle && (batchSize < laneCount || !batch.hasKpm())) {
        continue;
      }
      if (numRandomVectors - vectorsProcessed < laneCount) {
        continue;
      }

      std::array<id<MTLBuffer>, 3> bufU;
      for (id<MTLBuffer> __strong& buffer : bufU) {
        buffer = makeBuffer(device, sizeof(float) * laneCount * N);
      }
      id<MTLBuffer> bufPartials =
        makeBuffer(device, sizeof(float) * 2 * laneCount * numTgs);
      id<MTLBuffer> bufDots =
        makeBuffer(device, sizeof(float) * laneCount * (numMoments + 1));

      while (numRandomVectors - vectorsProcessed >= laneCount) {
        float* u0 = static_cast<float*>([bufU[0] contents]);
        for (size_t b = 0; b < laneCount; ++b) {
          makeStartVector(vectorsProcessed + b, start);
          for (size_t i = 0; i < N; ++i) {
            u0[laneCount * i + b] =
              static_cast<float>(start[static_cast<Eigen::Index>(i)]);
          }
        }

        runKpmBatch(backend.getQueue(),
                    batch,
                    csr,
                    bufU,
                    bufPartials,
                    bufDots,
                    static_cast<float>(c),
                    static_cast<float>(w),
                    N,
                    numTgs,
                    numMoments);

        accumulateBatchMoments(
          static_cast<const float*>([bufDots contents]),
          numMoments,
          laneCount,
          avgMoments);
        vectorsProcessed += laneCount;
      }
    }

    avgMoments /= static_cast<double>(numRandomVectors);
    return avgMoments;
  }
}

size_t
computeSLQMetal(const Eigen::SparseMatrix<double>& mat,
                const size_t numRandomVectors,
                const StartVectorGenerator& makeStartVector,
                const size_t numSteps,
                const double totalWeight,
                std::vector<double>& outLambdaNodes,
                std::vector<double>& outDeltaN)
{
  const Eigen::Index n = mat.rows();
  if (n == 0 || numSteps == 0 || numRandomVectors == 0) {
    return 0;
  }

  MetalBackend& backend = MetalBackend::instance();
  RUNTIME_EXP_IFN(backend.isAvailable(),
                  "Metal GPU backend is not available on this device");

  const size_t maxSteps = std::min(numSteps, static_cast<size_t>(n));
  const double scale = mat.diagonal().cwiseAbs().maxCoeff();
  const float breakdown = static_cast<float>(1e-7 * scale);
  const double zeroTolerance =
    4.0 * static_cast<double>(std::numeric_limits<float>::epsilon()) * scale;
  size_t numUsed = 0;

  @autoreleasepool {
    id<MTLDevice> device = backend.getDevice();
    id<MTLCommandQueue> queue = backend.getQueue();
    const CsrBuffers csr(device, mat);

    const uint32_t N = static_cast<uint32_t>(n);
    const uint32_t numTgs = (N + kThreadgroupSize - 1) / kThreadgroupSize;
    Eigen::VectorXd start(n);

    const auto runLanczosBatch = [&](const BatchPipelines& batch,
                                     const size_t firstVector) {
      const size_t laneCount = batch.laneCount();
      const size_t vectorBytes = sizeof(float) * laneCount * N;
      const size_t scalarBytes = sizeof(float) * laneCount * maxSteps;
      id<MTLBuffer> bufQPrev = makeBuffer(device, vectorBytes);
      id<MTLBuffer> bufQCurr = makeBuffer(device, vectorBytes);
      id<MTLBuffer> bufW = makeBuffer(device, vectorBytes);
      id<MTLBuffer> bufPartials =
        makeBuffer(device, sizeof(float) * laneCount * numTgs);
      id<MTLBuffer> bufAlpha = makeBuffer(device, scalarBytes);
      id<MTLBuffer> bufBeta = makeBuffer(device, scalarBytes);
      id<MTLBuffer> bufInvBeta = makeBuffer(device, scalarBytes);

      std::vector<char> isUsed(laneCount, 0);
      float* qCurrPtr = static_cast<float*>([bufQCurr contents]);
      for (size_t b = 0; b < laneCount; ++b) {
        makeStartVector(firstVector + b, start);
        const double norm = start.norm();
        isUsed[b] = norm >= 1e-13 ? 1 : 0;
        const double invNorm = isUsed[b] != 0 ? 1.0 / norm : 0.0;
        for (uint32_t i = 0; i < N; ++i) {
          qCurrPtr[static_cast<size_t>(i) * laneCount + b] = static_cast<float>(
            start[static_cast<Eigen::Index>(i)] * invNorm);
        }
      }
      std::memset([bufQPrev contents], 0, vectorBytes);

      const NSUInteger scalarStride = laneCount * sizeof(float);
      id<MTLBuffer> qPrev = bufQPrev;
      id<MTLBuffer> qCurr = bufQCurr;
      const size_t chunk = stepsPerCommandBuffer(N, laneCount);

      for (size_t first = 0; first < maxSteps; first += chunk) {
        @autoreleasepool {
          id<MTLCommandBuffer> cmd = [queue commandBuffer];
          id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
          for (size_t step = first; step < std::min(first + chunk, maxSteps);
               ++step) {
            const uint32_t hasPrev = (step > 0) ? 1u : 0u;
            const NSUInteger prevBetaOffset =
              (step > 0) ? static_cast<NSUInteger>(step - 1) * scalarStride : 0;
            const NSUInteger currScalarOffset =
              static_cast<NSUInteger>(step) * scalarStride;

            [enc setComputePipelineState:batch.slqSpmmSub];
            csr.bind(enc, 9);
            [enc setBuffer:qCurr offset:0 atIndex:3];
            [enc setBuffer:qPrev offset:0 atIndex:4];
            [enc setBuffer:bufW offset:0 atIndex:5];
            [enc setBuffer:bufBeta offset:prevBetaOffset atIndex:6];
            [enc setBytes:&N length:sizeof(uint32_t) atIndex:7];
            [enc setBytes:&hasPrev length:sizeof(uint32_t) atIndex:8];
            dispatchRows(enc, N);

            [enc setComputePipelineState:batch.kpmDot];
            [enc setBuffer:qCurr offset:0 atIndex:0];
            [enc setBuffer:bufW offset:0 atIndex:1];
            [enc setBuffer:bufPartials offset:0 atIndex:2];
            [enc setBytes:&N length:sizeof(uint32_t) atIndex:3];
            dispatchGroups(enc, numTgs);
            encodeReduction(enc,
                            batch,
                            bufPartials,
                            0,
                            bufAlpha,
                            currScalarOffset,
                            numTgs);

            [enc setComputePipelineState:batch.slqAxpyNorm2];
            [enc setBuffer:qCurr offset:0 atIndex:0];
            [enc setBuffer:bufW offset:0 atIndex:1];
            [enc setBuffer:bufAlpha offset:currScalarOffset atIndex:2];
            [enc setBuffer:bufPartials offset:0 atIndex:3];
            [enc setBytes:&N length:sizeof(uint32_t) atIndex:4];
            dispatchGroups(enc, numTgs);

            if (step + 1 < maxSteps) {
              [enc setComputePipelineState:batch.slqReduceBetaInv];
              [enc setBuffer:bufPartials offset:0 atIndex:0];
              [enc setBuffer:bufBeta offset:currScalarOffset atIndex:1];
              [enc setBuffer:bufInvBeta offset:currScalarOffset atIndex:2];
              [enc setBytes:&numTgs length:sizeof(uint32_t) atIndex:3];
              [enc setBytes:&breakdown length:sizeof(float) atIndex:4];
              dispatchGroups(enc, 1);

              [enc setComputePipelineState:batch.slqScaleNext];
              [enc setBuffer:bufW offset:0 atIndex:0];
              [enc setBuffer:qPrev offset:0 atIndex:1];
              [enc setBuffer:bufInvBeta offset:currScalarOffset atIndex:2];
              [enc setBytes:&N length:sizeof(uint32_t) atIndex:3];
              dispatchRows(enc, N);

              id<MTLBuffer> tmp = qPrev;
              qPrev = qCurr;
              qCurr = tmp;
            }
          }
          [enc endEncoding];
          commitAndWait(cmd);
        }
      }

      const float* alphaPtr = static_cast<const float*>([bufAlpha contents]);
      const float* betaPtr = static_cast<const float*>([bufBeta contents]);

      for (size_t b = 0; b < laneCount; ++b) {
        if (isUsed[b] == 0) {
          continue;
        }
        ++numUsed;
        std::vector<double> alpha;
        std::vector<double> beta;
        alpha.reserve(maxSteps);
        beta.reserve(maxSteps);

        for (size_t step = 0; step < maxSteps; ++step) {
          const float a = alphaPtr[step * laneCount + b];
          RUNTIME_EXP_IFN(std::isfinite(a),
                          "Metal Lanczos iteration produced non-finite values");
          alpha.push_back(static_cast<double>(a));
          if (step + 1 < maxSteps) {
            const float bVal = betaPtr[step * laneCount + b];
            if (!(bVal > breakdown)) {
              break;
            }
            beta.push_back(static_cast<double>(bVal));
          }
        }

        appendRitzQuadrature(
          alpha, beta, totalWeight, zeroTolerance, outLambdaNodes, outDeltaN);
      }
    };

    size_t processed = 0;
    for (const BatchPipelines& batch : backend.getBatches()) {
      if (!batch.hasSlq()) {
        continue;
      }
      while (numRandomVectors - processed >= batch.laneCount()) {
        @autoreleasepool {
          runLanczosBatch(batch, processed);
        }
        processed += batch.laneCount();
      }
    }
  }
  return numUsed;
}

} // namespace pylimer_tools::calc
