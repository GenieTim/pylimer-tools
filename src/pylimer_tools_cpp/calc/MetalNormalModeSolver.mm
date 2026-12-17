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
#include <numeric>
#include <random>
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
inline T inverse_or_zero(T b) { return select(T(0.0f), 1.0f / b, b > T(1e-6f)); }
inline Float8 inverse_or_zero(Float8 b) { return Float8(inverse_or_zero(b.lo), inverse_or_zero(b.hi)); }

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

template <typename T>
inline T csr_row_product(
    device const uint* row_ptrs,
    device const uint* col_indices,
    device const float* values,
    device const T* x,
    uint row)
{
    const uint end = row_ptrs[row + 1];
    T y = T(0.0f);
    for (uint k = row_ptrs[row]; k < end; ++k) {
        y += values[k] * x[col_indices[k]];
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
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    const T y = csr_row_product(row_ptrs, col_indices, values, u0, row);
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
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    const T y = csr_row_product(row_ptrs, col_indices, values, u_curr, row);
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
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    T y = csr_row_product(row_ptrs, col_indices, values, q_curr, row);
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
[[kernel]] void slq_reduce_alpha(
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
        invBetaOut[0] = inverse_or_zero(b);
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
    INSTANTIATE_KERNEL(slq_reduce_alpha, suffix, T) \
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
    id<MTLComputePipelineState> slqReduceAlpha = nil;
    id<MTLComputePipelineState> slqAxpyNorm2 = nil;
    id<MTLComputePipelineState> slqReduceBetaInv = nil;
    id<MTLComputePipelineState> slqScaleNext = nil;

    size_t laneCount() const { return static_cast<size_t>(width); }

    bool hasKpm() const { return kpmFirst && kpmRec && kpmDot && kpmDotPair; }

    bool hasSlq() const
    {
      return kpmDot && slqSpmmSub && slqReduceAlpha && slqAxpyNorm2 &&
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
    batch.slqReduceAlpha = make(@"slq_reduce_alpha");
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

  void encodeKpmBatch(id<MTLComputeCommandEncoder> enc,
                      const BatchPipelines& batch,
                      id<MTLBuffer> bufRowPtr,
                      id<MTLBuffer> bufColIdx,
                      id<MTLBuffer> bufValues,
                      id<MTLBuffer> bufU[3],
                      id<MTLBuffer> bufPartials,
                      const float cVal,
                      const float wVal,
                      const uint32_t nVal,
                      const uint32_t tgSize,
                      const uint32_t numTgs,
                      const size_t numMoments)
  {
    const NSUInteger slotStride =
      static_cast<NSUInteger>(numTgs) * batch.laneCount() * sizeof(float);

    if (numMoments == 1) {
      [enc setComputePipelineState:batch.kpmDot];
      [enc setBuffer:bufU[0] offset:0 atIndex:0];
      [enc setBuffer:bufU[0] offset:0 atIndex:1];
      [enc setBuffer:bufPartials offset:0 atIndex:2];
      [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:3];
      [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];
      return;
    }

    // u1 = (A * u0 - c * u0) / w
    [enc setComputePipelineState:batch.kpmFirst];
    [enc setBuffer:bufRowPtr offset:0 atIndex:0];
    [enc setBuffer:bufColIdx offset:0 atIndex:1];
    [enc setBuffer:bufValues offset:0 atIndex:2];
    [enc setBuffer:bufU[0] offset:0 atIndex:3];
    [enc setBuffer:bufU[1] offset:0 atIndex:4];
    [enc setBytes:&cVal length:sizeof(float) atIndex:5];
    [enc setBytes:&wVal length:sizeof(float) atIndex:6];
    [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:7];
    [enc dispatchThreads:MTLSizeMake(nVal, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(std::min(nVal, 256u), 1, 1)];

    // Fused pair dot: slot 0 = <u0, u0>, slot 1 = <u0, u1>
    [enc setComputePipelineState:batch.kpmDotPair];
    [enc setBuffer:bufU[0] offset:0 atIndex:0];
    [enc setBuffer:bufU[1] offset:0 atIndex:1];
    [enc setBuffer:bufPartials offset:0 atIndex:2];
    [enc setBuffer:bufPartials offset:slotStride atIndex:3];
    [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:4];
    [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];

    int prevIdx = 0;
    int currIdx = 1;
    int nextIdx = 2;

    // Chebyshev product identity:
    // mu_{2k}   = 2 <u_k, u_k>     - mu_0
    // mu_{2k+1} = 2 <u_k, u_{k+1}> - mu_1
    for (size_t k = 1; 2 * k < numMoments; ++k) {
      if (2 * k + 1 < numMoments) {
        [enc setComputePipelineState:batch.kpmRec];
        [enc setBuffer:bufRowPtr offset:0 atIndex:0];
        [enc setBuffer:bufColIdx offset:0 atIndex:1];
        [enc setBuffer:bufValues offset:0 atIndex:2];
        [enc setBuffer:bufU[currIdx] offset:0 atIndex:3];
        [enc setBuffer:bufU[prevIdx] offset:0 atIndex:4];
        [enc setBuffer:bufU[nextIdx] offset:0 atIndex:5];
        [enc setBytes:&cVal length:sizeof(float) atIndex:6];
        [enc setBytes:&wVal length:sizeof(float) atIndex:7];
        [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:8];
        [enc dispatchThreads:MTLSizeMake(nVal, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(std::min(nVal, 256u), 1, 1)];

        [enc setComputePipelineState:batch.kpmDotPair];
        [enc setBuffer:bufU[currIdx] offset:0 atIndex:0];
        [enc setBuffer:bufU[nextIdx] offset:0 atIndex:1];
        [enc setBuffer:bufPartials offset:(2 * k) * slotStride atIndex:2];
        [enc setBuffer:bufPartials offset:(2 * k + 1) * slotStride atIndex:3];
        [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:4];
        [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];

        const int tmp = prevIdx;
        prevIdx = currIdx;
        currIdx = nextIdx;
        nextIdx = tmp;
      } else {
        [enc setComputePipelineState:batch.kpmDot];
        [enc setBuffer:bufU[currIdx] offset:0 atIndex:0];
        [enc setBuffer:bufU[currIdx] offset:0 atIndex:1];
        [enc setBuffer:bufPartials offset:(2 * k) * slotStride atIndex:2];
        [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:3];
        [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];
      }
    }
  }

  void accumulateBatchMoments(const float* parts,
                              const uint32_t numTgs,
                              const size_t numMoments,
                              const size_t laneCount,
                              Eigen::VectorXd& avgMoments)
  {
    auto sumSlot = [parts, numTgs, laneCount](const size_t slot) -> double {
      double acc = 0.0;
      const size_t base = slot * static_cast<size_t>(numTgs) * laneCount;
      for (uint32_t tg = 0; tg < numTgs; ++tg) {
        const size_t rowBase = base + static_cast<size_t>(tg) * laneCount;
        for (size_t b = 0; b < laneCount; ++b) {
          acc += static_cast<double>(parts[rowBase + b]);
        }
      }
      return acc;
    };

    const double sum0 = sumSlot(0);
    avgMoments[0] += sum0;
    if (numMoments == 1) {
      return;
    }

    const double sum1 = sumSlot(1);
    avgMoments[1] += sum1;

    for (size_t k = 1; 2 * k < numMoments; ++k) {
      const double sumSelf = sumSlot(2 * k);
      avgMoments[static_cast<Eigen::Index>(2 * k)] += 2.0 * sumSelf - sum0;
      if (2 * k + 1 < numMoments) {
        const double sumCross = sumSlot(2 * k + 1);
        avgMoments[static_cast<Eigen::Index>(2 * k + 1)] +=
          2.0 * sumCross - sum1;
      }
    }
  }

} // namespace

Eigen::VectorXd
computeChebyshevMomentsKPMMetal(const Eigen::SparseMatrix<double>& mat,
                                size_t numMoments,
                                size_t numRandomVectors,
                                double c,
                                double w,
                                size_t batchSize)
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
    id<MTLCommandQueue> queue = backend.getQueue();

    const uint32_t N = static_cast<uint32_t>(n);
    const uint32_t nVal = N;
    const float cVal = static_cast<float>(c);
    const float wVal = static_cast<float>(w);

    const size_t nnz = static_cast<size_t>(mat.nonZeros());
    std::vector<uint32_t> rowPtrs(N + 1);
    std::vector<uint32_t> colIndices(nnz);
    std::vector<float> values(nnz);
    for (uint32_t i = 0; i <= N; ++i) {
      rowPtrs[i] = static_cast<uint32_t>(mat.outerIndexPtr()[i]);
    }
    for (size_t i = 0; i < nnz; ++i) {
      colIndices[i] = static_cast<uint32_t>(mat.innerIndexPtr()[i]);
      values[i] = static_cast<float>(mat.valuePtr()[i]);
    }

    id<MTLBuffer> bufRowPtr =
      [device newBufferWithBytes:rowPtrs.data()
                          length:sizeof(uint32_t) * rowPtrs.size()
                         options:MTLResourceStorageModeShared];
    id<MTLBuffer> bufColIdx =
      [device newBufferWithBytes:colIndices.data()
                          length:sizeof(uint32_t) * colIndices.size()
                         options:MTLResourceStorageModeShared];
    id<MTLBuffer> bufValues =
      [device newBufferWithBytes:values.data()
                          length:sizeof(float) * values.size()
                         options:MTLResourceStorageModeShared];

    const uint32_t tgSize = 256;
    const uint32_t numTgs = (N + tgSize - 1) / tgSize;

    const Eigen::Index numMomentsIdx = static_cast<Eigen::Index>(numMoments);
    Eigen::VectorXd avgMoments = Eigen::VectorXd::Zero(numMomentsIdx);

    std::mt19937_64 rng(42);
    std::uniform_int_distribution<int> coin(0, 1);
    const double scale = 1.0 / std::sqrt(static_cast<double>(n));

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

      id<MTLBuffer> bufU[3] = { nil, nil, nil };
      for (int k = 0; k < 3; ++k) {
        bufU[k] = [device newBufferWithLength:sizeof(float) * laneCount * N
                                      options:MTLResourceStorageModeShared];
      }
      id<MTLBuffer> bufPartials = [device
        newBufferWithLength:sizeof(float) * laneCount * numMoments * numTgs
                    options:MTLResourceStorageModeShared];

      while (numRandomVectors - vectorsProcessed >= laneCount) {
        float* u0 = static_cast<float*>([bufU[0] contents]);
        for (size_t b = 0; b < laneCount; ++b) {
          for (size_t i = 0; i < N; ++i) {
            u0[laneCount * i + b] =
              static_cast<float>(coin(rng) ? scale : -scale);
          }
        }

        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

        encodeKpmBatch(enc,
                       batch,
                       bufRowPtr,
                       bufColIdx,
                       bufValues,
                       bufU,
                       bufPartials,
                       cVal,
                       wVal,
                       nVal,
                       tgSize,
                       numTgs,
                       numMoments);

        [enc endEncoding];
        [cmd commit];
        [cmd waitUntilCompleted];

        const float* parts = static_cast<const float*>([bufPartials contents]);
        accumulateBatchMoments(
          parts, numTgs, numMoments, laneCount, avgMoments);
        vectorsProcessed += laneCount;
      }
    }

    avgMoments /= static_cast<double>(numRandomVectors);
    avgMoments.array() *= computeJacksonKernel(numMoments).array();
    return avgMoments;
  }
}

void
computeSLQMetal(const Eigen::SparseMatrix<double>& mat,
                const std::vector<Eigen::VectorXd>& initialVectors,
                const size_t numSteps,
                std::vector<double>& outLambdaNodes,
                std::vector<double>& outDeltaN)
{
  const Eigen::Index n = mat.rows();
  const size_t numRandomVectors = initialVectors.size();
  if (n == 0 || numSteps == 0 || numRandomVectors == 0) {
    return;
  }

  MetalBackend& backend = MetalBackend::instance();
  RUNTIME_EXP_IFN(backend.isAvailable(),
                  "Metal GPU backend is not available on this device");

  const size_t maxSteps = std::min(numSteps, static_cast<size_t>(n));
  const double invR = 1.0 / static_cast<double>(numRandomVectors);

  std::vector<size_t> activeIndices;
  std::vector<double> activeNorm2;
  activeIndices.reserve(numRandomVectors);
  activeNorm2.reserve(numRandomVectors);

  for (size_t r = 0; r < numRandomVectors; ++r) {
    INVALIDARG_EXP_IFN(initialVectors[r].size() == n,
                       "Initial SLQ vector size does not match matrix size");
    const double normV = initialVectors[r].norm();
    if (normV >= 1e-13) {
      activeIndices.push_back(r);
      activeNorm2.push_back(normV * normV);
    }
  }
  if (activeIndices.empty()) {
    return;
  }

  @autoreleasepool {
    id<MTLDevice> device = backend.getDevice();
    id<MTLCommandQueue> queue = backend.getQueue();

    const uint32_t N = static_cast<uint32_t>(n);
    const uint32_t nVal = N;
    const uint32_t tgSize = 256;
    const uint32_t numTgs = (N + tgSize - 1) / tgSize;
    const uint32_t numTgsVal = numTgs;

    const size_t nnz = static_cast<size_t>(mat.nonZeros());
    std::vector<uint32_t> rowPtrs(N + 1);
    std::vector<uint32_t> colIndices(nnz);
    std::vector<float> values(nnz);
    for (uint32_t i = 0; i <= N; ++i) {
      rowPtrs[i] = static_cast<uint32_t>(mat.outerIndexPtr()[i]);
    }
    for (size_t i = 0; i < nnz; ++i) {
      colIndices[i] = static_cast<uint32_t>(mat.innerIndexPtr()[i]);
      values[i] = static_cast<float>(mat.valuePtr()[i]);
    }

    id<MTLBuffer> bufRowPtr =
      [device newBufferWithBytes:rowPtrs.data()
                          length:sizeof(uint32_t) * rowPtrs.size()
                         options:MTLResourceStorageModeShared];
    id<MTLBuffer> bufColIdx =
      [device newBufferWithBytes:colIndices.data()
                          length:sizeof(uint32_t) * colIndices.size()
                         options:MTLResourceStorageModeShared];
    id<MTLBuffer> bufValues =
      [device newBufferWithBytes:values.data()
                          length:sizeof(float) * values.size()
                         options:MTLResourceStorageModeShared];

    const auto runLanczosBatch = [&](const BatchPipelines& batch,
                                     const size_t startActiveIdx) {
      const size_t laneCount = batch.laneCount();
      id<MTLBuffer> bufQPrev =
        [device newBufferWithLength:sizeof(float) * laneCount * N
                            options:MTLResourceStorageModeShared];
      id<MTLBuffer> bufQCurr =
        [device newBufferWithLength:sizeof(float) * laneCount * N
                            options:MTLResourceStorageModeShared];
      id<MTLBuffer> bufW =
        [device newBufferWithLength:sizeof(float) * laneCount * N
                            options:MTLResourceStorageModeShared];
      id<MTLBuffer> bufPartials =
        [device newBufferWithLength:sizeof(float) * laneCount * numTgs
                            options:MTLResourceStorageModeShared];
      id<MTLBuffer> bufAlpha =
        [device newBufferWithLength:sizeof(float) * laneCount * maxSteps
                            options:MTLResourceStorageModeShared];
      id<MTLBuffer> bufBeta =
        [device newBufferWithLength:sizeof(float) * laneCount * maxSteps
                            options:MTLResourceStorageModeShared];
      id<MTLBuffer> bufInvBeta =
        [device newBufferWithLength:sizeof(float) * laneCount * maxSteps
                            options:MTLResourceStorageModeShared];

      float* qCurrPtr = static_cast<float*>([bufQCurr contents]);
      for (size_t b = 0; b < laneCount; ++b) {
        const size_t vecIdx = activeIndices[startActiveIdx + b];
        const double normV = std::sqrt(activeNorm2[startActiveIdx + b]);
        const double invNorm = 1.0 / normV;
        const Eigen::VectorXd& v = initialVectors[vecIdx];
        for (uint32_t i = 0; i < N; ++i) {
          qCurrPtr[static_cast<size_t>(i) * laneCount + b] =
            static_cast<float>(v[static_cast<Eigen::Index>(i)] * invNorm);
        }
      }
      std::memset([bufQPrev contents], 0, sizeof(float) * laneCount * N);

      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

      const NSUInteger scalarStride = laneCount * sizeof(float);
      id<MTLBuffer> qPrev = bufQPrev;
      id<MTLBuffer> qCurr = bufQCurr;

      for (size_t step = 0; step < maxSteps; ++step) {
        const uint32_t hasPrev = (step > 0) ? 1u : 0u;
        const NSUInteger prevBetaOffset =
          (step > 0) ? static_cast<NSUInteger>(step - 1) * scalarStride : 0;
        const NSUInteger currScalarOffset =
          static_cast<NSUInteger>(step) * scalarStride;

        [enc setComputePipelineState:batch.slqSpmmSub];
        [enc setBuffer:bufRowPtr offset:0 atIndex:0];
        [enc setBuffer:bufColIdx offset:0 atIndex:1];
        [enc setBuffer:bufValues offset:0 atIndex:2];
        [enc setBuffer:qCurr offset:0 atIndex:3];
        [enc setBuffer:qPrev offset:0 atIndex:4];
        [enc setBuffer:bufW offset:0 atIndex:5];
        [enc setBuffer:bufBeta offset:prevBetaOffset atIndex:6];
        [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:7];
        [enc setBytes:&hasPrev length:sizeof(uint32_t) atIndex:8];
        [enc dispatchThreads:MTLSizeMake(N, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(std::min(N, 256u), 1, 1)];

        [enc setComputePipelineState:batch.kpmDot];
        [enc setBuffer:qCurr offset:0 atIndex:0];
        [enc setBuffer:bufW offset:0 atIndex:1];
        [enc setBuffer:bufPartials offset:0 atIndex:2];
        [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:3];
        [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];

        [enc setComputePipelineState:batch.slqReduceAlpha];
        [enc setBuffer:bufPartials offset:0 atIndex:0];
        [enc setBuffer:bufAlpha offset:currScalarOffset atIndex:1];
        [enc setBytes:&numTgsVal length:sizeof(uint32_t) atIndex:2];
        [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];

        [enc setComputePipelineState:batch.slqAxpyNorm2];
        [enc setBuffer:qCurr offset:0 atIndex:0];
        [enc setBuffer:bufW offset:0 atIndex:1];
        [enc setBuffer:bufAlpha offset:currScalarOffset atIndex:2];
        [enc setBuffer:bufPartials offset:0 atIndex:3];
        [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:4];
        [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];

        if (step + 1 < maxSteps) {
          [enc setComputePipelineState:batch.slqReduceBetaInv];
          [enc setBuffer:bufPartials offset:0 atIndex:0];
          [enc setBuffer:bufBeta offset:currScalarOffset atIndex:1];
          [enc setBuffer:bufInvBeta offset:currScalarOffset atIndex:2];
          [enc setBytes:&numTgsVal length:sizeof(uint32_t) atIndex:3];
          [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];

          [enc setComputePipelineState:batch.slqScaleNext];
          [enc setBuffer:bufW offset:0 atIndex:0];
          [enc setBuffer:qPrev offset:0 atIndex:1];
          [enc setBuffer:bufInvBeta offset:currScalarOffset atIndex:2];
          [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:3];
          [enc dispatchThreads:MTLSizeMake(N, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(std::min(N, 256u), 1, 1)];

          id<MTLBuffer> tmp = qPrev;
          qPrev = qCurr;
          qCurr = tmp;
        }
      }

      [enc endEncoding];
      [cmd commit];
      [cmd waitUntilCompleted];

      const float* alphaPtr = static_cast<const float*>([bufAlpha contents]);
      const float* betaPtr = static_cast<const float*>([bufBeta contents]);

      for (size_t b = 0; b < laneCount; ++b) {
        std::vector<double> alphaVec;
        std::vector<double> betaVec;
        alphaVec.reserve(maxSteps);
        betaVec.reserve(maxSteps > 0 ? maxSteps - 1 : 0);

        for (size_t step = 0; step < maxSteps; ++step) {
          const float a = alphaPtr[step * laneCount + b];
          if (!std::isfinite(a)) {
            break;
          }
          alphaVec.push_back(static_cast<double>(a));
          if (step + 1 < maxSteps) {
            const float bVal = betaPtr[step * laneCount + b];
            if (!std::isfinite(bVal) || bVal <= 1e-6f) {
              break;
            }
            betaVec.push_back(static_cast<double>(bVal));
          }
        }

        const Eigen::Index mActual = static_cast<Eigen::Index>(alphaVec.size());
        if (mActual == 0) {
          continue;
        }
        const double normV2 = activeNorm2[startActiveIdx + b];

        if (mActual == 1) {
          if (alphaVec[0] > 1e-11) {
            outLambdaNodes.push_back(alphaVec[0]);
            outDeltaN.push_back(normV2 * invR);
          }
          continue;
        }

        const Eigen::VectorXd diag =
          Eigen::Map<const Eigen::VectorXd>(alphaVec.data(), mActual);
        const Eigen::VectorXd subdiag =
          Eigen::Map<const Eigen::VectorXd>(betaVec.data(), mActual - 1);
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> tridiagSolver;
        tridiagSolver.computeFromTridiagonal(
          diag, subdiag, Eigen::ComputeEigenvectors);
        if (tridiagSolver.info() != Eigen::Success) {
          continue;
        }

        const Eigen::VectorXd& evals = tridiagSolver.eigenvalues();
        const Eigen::MatrixXd& evecs = tridiagSolver.eigenvectors();
        for (Eigen::Index j = 0; j < mActual; ++j) {
          const double lam = evals[j];
          if (lam > 1e-11) {
            const double q0j = evecs(0, j);
            outLambdaNodes.push_back(lam);
            outDeltaN.push_back(normV2 * q0j * q0j * invR);
          }
        }
      }
    };

    const size_t totalActive = activeIndices.size();
    size_t processed = 0;
    for (const BatchPipelines& batch : backend.getBatches()) {
      if (!batch.hasSlq()) {
        continue;
      }
      while (totalActive - processed >= batch.laneCount()) {
        runLanczosBatch(batch, processed);
        processed += batch.laneCount();
      }
    }
  }
}

} // namespace pylimer_tools::calc
