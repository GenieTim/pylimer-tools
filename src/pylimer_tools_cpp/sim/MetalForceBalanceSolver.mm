#include "MetalForceBalanceSolver.h"
#include "../utils/MetalContext.h"
#include "../utils/SparseLDLTSolver.h"
#include "../utils/utilityMacros.h"

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <simd/simd.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <memory>
#include <mutex>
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
  float rho_new;
  float pAp;
  float alpha;
  float beta;
  float initial_rho;
  float tolSq;
  uint32_t converged;
  uint32_t iter;
  uint32_t maxIters;
};
#pragma pack(pop)

static const char* metalForceBalanceShaders = R"(
#include <metal_stdlib>
using namespace metal;

struct CGState {
    float rho;
    float rho_new;
    float pAp;
    float alpha;
    float beta;
    float initial_rho;
    float tolSq;
    uint converged;
    uint iter;
    uint maxIters;
};

// ============================================================================
// 1D SpMV Kernels
// ============================================================================

// 1. Scalar SpMV (baseline/fallback)
kernel void csr_spmv(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float* x [[buffer(3)]],
    device float* y [[buffer(4)]],
    constant uint& numRows [[buffer(5)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= numRows) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float sum = 0.0f;
    for (uint k = start; k < end; ++k) {
        sum += values[k] * x[col_indices[k]];
    }
    y[row] = sum;
}

// 2. SIMDgroup-Cooperative SpMV (8 threads per row, coalesced memory access, simd_shuffle_down)
kernel void csr_spmv_coop8(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float* x [[buffer(3)]],
    device float* y [[buffer(4)]],
    device const CGState* state [[buffer(5)]],
    constant uint& numRows [[buffer(6)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    if (state != nullptr && state->converged != 0) return;
    uint row = gid / 8;
    uint lane = simd_lane % 8;
    if (row >= numRows) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float sum = 0.0f;
    for (uint k = start + lane; k < end; k += 8) {
        sum += values[k] * x[col_indices[k]];
    }
    sum += simd_shuffle_down(sum, 4);
    sum += simd_shuffle_down(sum, 2);
    sum += simd_shuffle_down(sum, 1);
    if (lane == 0) {
        y[row] = sum;
    }
}

// SIMDgroup-Cooperative SpMV (stateless)
kernel void csr_spmv_coop8_stateless(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float* x [[buffer(3)]],
    device float* y [[buffer(4)]],
    constant uint& numRows [[buffer(5)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    uint row = gid / 8;
    uint lane = simd_lane % 8;
    if (row >= numRows) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float sum = 0.0f;
    for (uint k = start + lane; k < end; k += 8) {
        sum += values[k] * x[col_indices[k]];
    }
    sum += simd_shuffle_down(sum, 4);
    sum += simd_shuffle_down(sum, 2);
    sum += simd_shuffle_down(sum, 1);
    if (lane == 0) {
        y[row] = sum;
    }
}

// ============================================================================
// Multi-RHS 3D Block-SpMV (3x Memory Bandwidth Reduction)
// ============================================================================

inline float3 simd_shuffle_down_float3(float3 v, ushort delta) {
    return float3(
        simd_shuffle_down(v.x, delta),
        simd_shuffle_down(v.y, delta),
        simd_shuffle_down(v.z, delta)
    );
}

kernel void csr_spmm_3rhs(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float* x [[buffer(3)]],
    device float* y [[buffer(4)]],
    device const CGState* state [[buffer(5)]],
    constant uint& numNodes [[buffer(6)]],
    uint row [[thread_position_in_grid]])
{
    if (state != nullptr && state->converged != 0) return;
    if (row >= numNodes) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float sx = 0.0f;
    float sy = 0.0f;
    float sz = 0.0f;
    for (uint k = start; k < end; ++k) {
        float v = values[k];
        uint c3 = col_indices[k] * 3u;
        sx = fma(v, x[c3 + 0u], sx);
        sy = fma(v, x[c3 + 1u], sy);
        sz = fma(v, x[c3 + 2u], sz);
    }
    uint r3 = row * 3u;
    y[r3 + 0u] = sx;
    y[r3 + 1u] = sy;
    y[r3 + 2u] = sz;
}

kernel void csr_spmm_3rhs_1t_stateless(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float* x [[buffer(3)]],
    device float* y [[buffer(4)]],
    constant uint& numNodes [[buffer(5)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= numNodes) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float sx = 0.0f;
    float sy = 0.0f;
    float sz = 0.0f;
    for (uint k = start; k < end; ++k) {
        float v = values[k];
        uint c3 = col_indices[k] * 3u;
        sx = fma(v, x[c3 + 0u], sx);
        sy = fma(v, x[c3 + 1u], sy);
        sz = fma(v, x[c3 + 2u], sz);
    }
    uint r3 = row * 3u;
    y[r3 + 0u] = sx;
    y[r3 + 1u] = sy;
    y[r3 + 2u] = sz;
}

kernel void csr_spmm_3rhs_coop8(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const packed_float3* x [[buffer(3)]],
    device packed_float3* y [[buffer(4)]],
    device const CGState* state [[buffer(5)]],
    constant uint& numNodes [[buffer(6)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    if (state != nullptr && state->converged != 0) return;
    uint row = gid / 8;
    uint lane = simd_lane % 8;
    if (row >= numNodes) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 8) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 4);
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

// 2. SIMDgroup-Cooperative 3-RHS SpMM with 2 threads per row (optimized for degree-2 polymer chain beads)
kernel void csr_spmm_3rhs_coop2(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const packed_float3* x [[buffer(3)]],
    device packed_float3* y [[buffer(4)]],
    device const CGState* state [[buffer(5)]],
    constant uint& numNodes [[buffer(6)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    if (state != nullptr && state->converged != 0) return;
    uint row = gid / 2;
    uint lane = simd_lane % 2;
    if (row >= numNodes) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 2) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

kernel void csr_spmm_3rhs_coop2_stateless(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const packed_float3* x [[buffer(3)]],
    device packed_float3* y [[buffer(4)]],
    constant uint& numNodes [[buffer(5)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    uint row = gid / 2;
    uint lane = simd_lane % 2;
    if (row >= numNodes) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 2) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

// 3. SIMDgroup-Cooperative 3-RHS SpMM with 4 threads per row
kernel void csr_spmm_3rhs_coop4(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const packed_float3* x [[buffer(3)]],
    device packed_float3* y [[buffer(4)]],
    device const CGState* state [[buffer(5)]],
    constant uint& numNodes [[buffer(6)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    if (state != nullptr && state->converged != 0) return;
    uint row = gid / 4;
    uint lane = simd_lane % 4;
    if (row >= numNodes) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 4) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

kernel void csr_spmm_3rhs_coop4_stateless(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const packed_float3* x [[buffer(3)]],
    device packed_float3* y [[buffer(4)]],
    constant uint& numNodes [[buffer(5)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    uint row = gid / 4;
    uint lane = simd_lane % 4;
    if (row >= numNodes) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 4) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

kernel void csr_spmm_3rhs_stateless(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const packed_float3* x [[buffer(3)]],
    device packed_float3* y [[buffer(4)]],
    constant uint& numNodes [[buffer(5)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    uint row = gid / 8;
    uint lane = simd_lane % 8;
    if (row >= numNodes) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 8) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 4);
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

// ============================================================================
// Hybrid SIMDgroup SpMM: Degree-Aware Work-Queue Kernels
// ============================================================================

// Low-degree rows (linear chain beads, degree <= 3) dispatched with coop2
kernel void csr_spmm_3rhs_hybrid_low_coop2_stateless(
    device const uint* row_indices [[buffer(0)]],
    device const uint* row_ptrs [[buffer(1)]],
    device const uint* col_indices [[buffer(2)]],
    device const float* values [[buffer(3)]],
    device const packed_float3* x [[buffer(4)]],
    device packed_float3* y [[buffer(5)]],
    constant uint& numRows [[buffer(6)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    uint idx = gid / 2;
    uint lane = simd_lane % 2;
    if (idx >= numRows) return;
    uint row = row_indices[idx];
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 2) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

kernel void csr_spmm_3rhs_hybrid_low_coop2(
    device const uint* row_indices [[buffer(0)]],
    device const uint* row_ptrs [[buffer(1)]],
    device const uint* col_indices [[buffer(2)]],
    device const float* values [[buffer(3)]],
    device const packed_float3* x [[buffer(4)]],
    device packed_float3* y [[buffer(5)]],
    device const CGState* state [[buffer(6)]],
    constant uint& numRows [[buffer(7)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    if (state != nullptr && state->converged != 0) return;
    uint idx = gid / 2;
    uint lane = simd_lane % 2;
    if (idx >= numRows) return;
    uint row = row_indices[idx];
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 2) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

// High-degree rows (crosslinkers / slip-links) dispatched with coop8
kernel void csr_spmm_3rhs_hybrid_high_coop8_stateless(
    device const uint* row_indices [[buffer(0)]],
    device const uint* row_ptrs [[buffer(1)]],
    device const uint* col_indices [[buffer(2)]],
    device const float* values [[buffer(3)]],
    device const packed_float3* x [[buffer(4)]],
    device packed_float3* y [[buffer(5)]],
    constant uint& numRows [[buffer(6)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    uint idx = gid / 8;
    uint lane = simd_lane % 8;
    if (idx >= numRows) return;
    uint row = row_indices[idx];
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 8) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 4);
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

kernel void csr_spmm_3rhs_hybrid_high_coop8(
    device const uint* row_indices [[buffer(0)]],
    device const uint* row_ptrs [[buffer(1)]],
    device const uint* col_indices [[buffer(2)]],
    device const float* values [[buffer(3)]],
    device const packed_float3* x [[buffer(4)]],
    device packed_float3* y [[buffer(5)]],
    device const CGState* state [[buffer(6)]],
    constant uint& numRows [[buffer(7)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    if (state != nullptr && state->converged != 0) return;
    uint idx = gid / 8;
    uint lane = simd_lane % 8;
    if (idx >= numRows) return;
    uint row = row_indices[idx];
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 8) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 4);
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

// High-degree rows dispatched with coop16
kernel void csr_spmm_3rhs_hybrid_high_coop16_stateless(
    device const uint* row_indices [[buffer(0)]],
    device const uint* row_ptrs [[buffer(1)]],
    device const uint* col_indices [[buffer(2)]],
    device const float* values [[buffer(3)]],
    device const packed_float3* x [[buffer(4)]],
    device packed_float3* y [[buffer(5)]],
    constant uint& numRows [[buffer(6)]],
    uint gid [[thread_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]])
{
    uint idx = gid / 16;
    uint lane = simd_lane % 16;
    if (idx >= numRows) return;
    uint row = row_indices[idx];
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start + lane; k < end; k += 16) {
        sum += values[k] * float3(x[col_indices[k]]);
    }
    sum += simd_shuffle_down_float3(sum, 8);
    sum += simd_shuffle_down_float3(sum, 4);
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = packed_float3(sum);
    }
}

// ============================================================================
// Jacobi (Diagonal Scaling) Preconditioning Kernels
// ============================================================================

kernel void extract_inv_diagonal(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device float* invDiag [[buffer(3)]],
    constant uint& numRows [[buffer(4)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= numRows) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float d = 0.0f;
    for (uint k = start; k < end; ++k) {
        if (col_indices[k] == row) {
            d = values[k];
            break;
        }
    }
    invDiag[row] = (abs(d) > 1e-12f) ? (1.0f / d) : 1.0f;
}

// 1D Jacobi Application and Dot Product Reduction: z = invDiag * r, sum(r * z)
kernel void pcg_apply_jacobi_and_dot_1d(
    device const float* invDiag [[buffer(0)]],
    device const float* r [[buffer(1)]],
    device float* z [[buffer(2)]],
    device float* partialSums [[buffer(3)]],
    device const CGState* state [[buffer(4)]],
    constant uint& n [[buffer(5)]],
    threadgroup float* sharedData [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint tg_size [[threads_per_threadgroup]])
{
    if (state != nullptr && state->converged != 0) return;
    float sumVal = 0.0f;
    if (gid < n) {
        float invD = invDiag[gid];
        float r_val = r[gid];
        float z_val = invD * r_val;
        z[gid] = z_val;
        sumVal = r_val * z_val;
    }
    sharedData[tid] = sumVal;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    
    for (uint s = tg_size / 2; s > 0; s >>= 1) {
        if (tid < s) {
            sharedData[tid] += sharedData[tid + s];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    
    if (tid == 0) {
        partialSums[tg_id] = sharedData[0];
    }
}

// 3D Jacobi Application and Dot Product Reduction: z = invDiag * r, sum(dot(r, z))
kernel void pcg_apply_jacobi_and_dot_3d(
    device const float* invDiag [[buffer(0)]],
    device const packed_float3* r [[buffer(1)]],
    device packed_float3* z [[buffer(2)]],
    device float* partialSums [[buffer(3)]],
    device const CGState* state [[buffer(4)]],
    constant uint& numNodes [[buffer(5)]],
    threadgroup float* sharedData [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint tg_size [[threads_per_threadgroup]])
{
    if (state != nullptr && state->converged != 0) return;
    float sumVal = 0.0f;
    if (gid < numNodes) {
        float invD = invDiag[gid];
        float3 r_val = float3(r[gid]);
        float3 z_val = invD * r_val;
        z[gid] = packed_float3(z_val);
        sumVal = dot(r_val, z_val);
    }
    sharedData[tid] = sumVal;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    
    for (uint s = tg_size / 2; s > 0; s >>= 1) {
        if (tid < s) {
            sharedData[tid] += sharedData[tid + s];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    
    if (tid == 0) {
        partialSums[tg_id] = sharedData[0];
    }
}

// ============================================================================
// Vector Reductions and Updates
// ============================================================================

// 1D Dot product with parallel reduction
kernel void dot_product(
    device const float* a [[buffer(0)]],
    device const float* b [[buffer(1)]],
    device float* partialSums [[buffer(2)]],
    device const CGState* state [[buffer(3)]],
    constant uint& n [[buffer(4)]],
    threadgroup float* sharedData [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint tg_size [[threads_per_threadgroup]])
{
    if (state != nullptr && state->converged != 0) return;
    float val = (gid < n) ? a[gid] * b[gid] : 0.0f;
    sharedData[tid] = val;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    
    for (uint s = tg_size / 2; s > 0; s >>= 1) {
        if (tid < s) {
            sharedData[tid] += sharedData[tid + s];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    
    if (tid == 0) {
        partialSums[tg_id] = sharedData[0];
    }
}

// 3D Dot product with parallel reduction
kernel void dot_product_3d(
    device const packed_float3* a [[buffer(0)]],
    device const packed_float3* b [[buffer(1)]],
    device float* partialSums [[buffer(2)]],
    device const CGState* state [[buffer(3)]],
    constant uint& numNodes [[buffer(4)]],
    threadgroup float* sharedData [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint tg_size [[threads_per_threadgroup]])
{
    if (state != nullptr && state->converged != 0) return;
    float val = (gid < numNodes) ? dot(float3(a[gid]), float3(b[gid])) : 0.0f;
    sharedData[tid] = val;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    
    for (uint s = tg_size / 2; s > 0; s >>= 1) {
        if (tid < s) {
            sharedData[tid] += sharedData[tid + s];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    
    if (tid == 0) {
        partialSums[tg_id] = sharedData[0];
    }
}

// CG Step 1: Compute alpha = rho / pAp on GPU
kernel void cg_compute_alpha(
    device const float* partialSums [[buffer(0)]],
    device CGState* state [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    threadgroup float* sharedData [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]])
{
    if (state->converged != 0) return;
    float sum = 0.0f;
    for (uint i = tid; i < num_tgs; i += 256) {
        sum += partialSums[i];
    }
    sharedData[tid] = sum;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint s = 128; s > 0; s >>= 1) {
        if (tid < s) sharedData[tid] += sharedData[tid + s];
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (tid == 0) {
        float pAp = sharedData[0];
        state->pAp = pAp;
        if (abs(pAp) <= 1e-20f || !isfinite(pAp)) {
            state->converged = 1;
        } else {
            state->alpha = state->rho / pAp;
        }
    }
}

// CG Step 2: 1D x += alpha * p, r -= alpha * Ap
kernel void cg_update_x_r(
    device float* x [[buffer(0)]],
    device float* r [[buffer(1)]],
    device const float* p [[buffer(2)]],
    device const float* Ap [[buffer(3)]],
    device const CGState* state [[buffer(4)]],
    constant uint& n [[buffer(5)]],
    uint id [[thread_position_in_grid]])
{
    if (state->converged != 0 || id >= n) return;
    float alpha = state->alpha;
    x[id] += alpha * p[id];
    r[id] -= alpha * Ap[id];
}

// CG Step 2: 3D x += alpha * p, r -= alpha * Ap
kernel void cg_update_x_r_3d(
    device packed_float3* x [[buffer(0)]],
    device packed_float3* r [[buffer(1)]],
    device const packed_float3* p [[buffer(2)]],
    device const packed_float3* Ap [[buffer(3)]],
    device const CGState* state [[buffer(4)]],
    constant uint& numNodes [[buffer(5)]],
    uint id [[thread_position_in_grid]])
{
    if (state->converged != 0 || id >= numNodes) return;
    float alpha = state->alpha;
    x[id] = packed_float3(float3(x[id]) + alpha * float3(p[id]));
    r[id] = packed_float3(float3(r[id]) - alpha * float3(Ap[id]));
}

// CG Step 3: Compute beta and check convergence on GPU
kernel void cg_compute_beta(
    device const float* partialSums [[buffer(0)]],
    device CGState* state [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    threadgroup float* sharedData [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]])
{
    if (state->converged != 0) return;
    float sum = 0.0f;
    for (uint i = tid; i < num_tgs; i += 256) {
        sum += partialSums[i];
    }
    sharedData[tid] = sum;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint s = 128; s > 0; s >>= 1) {
        if (tid < s) sharedData[tid] += sharedData[tid + s];
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (tid == 0) {
        float rho_new = sharedData[0];
        state->rho_new = rho_new;
        state->iter++;
        if (abs(rho_new) / abs(state->initial_rho) < state->tolSq || state->iter >= state->maxIters) {
            state->converged = 1;
        } else {
            state->beta = rho_new / state->rho;
            state->rho = rho_new;
        }
    }
}

// CG Step 4: 1D p = r + beta * p
kernel void cg_update_p(
    device float* p [[buffer(0)]],
    device const float* r [[buffer(1)]],
    device const CGState* state [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint id [[thread_position_in_grid]])
{
    if (state->converged != 0 || id >= n) return;
    float beta = state->beta;
    p[id] = r[id] + beta * p[id];
}

// CG Step 4: 1D PCG p = z + beta * p
kernel void pcg_update_p_1d(
    device float* p [[buffer(0)]],
    device const float* z [[buffer(1)]],
    device const CGState* state [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint id [[thread_position_in_grid]])
{
    if (state->converged != 0 || id >= n) return;
    float beta = state->beta;
    p[id] = z[id] + beta * p[id];
}

// CG Step 4: 3D PCG p = z + beta * p
kernel void pcg_update_p_3d(
    device packed_float3* p [[buffer(0)]],
    device const packed_float3* z [[buffer(1)]],
    device const CGState* state [[buffer(2)]],
    constant uint& numNodes [[buffer(3)]],
    uint id [[thread_position_in_grid]])
{
    if (state->converged != 0 || id >= numNodes) return;
    float beta = state->beta;
    p[id] = packed_float3(float3(z[id]) + beta * float3(p[id]));
}

// ============================================================================
// Center-of-Mass (Zero-Mode) Projection (3D)
// ============================================================================

kernel void com_reduce_3d(
    device const float* x [[buffer(0)]],
    device float3* partialCom [[buffer(1)]],
    constant uint& numNodes [[buffer(2)]],
    threadgroup float3* sharedData [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint tg_size [[threads_per_threadgroup]])
{
    float3 val = (gid < numNodes) ? float3(x[3 * gid], x[3 * gid + 1], x[3 * gid + 2]) : float3(0.0f);
    sharedData[tid] = val;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    
    for (uint s = tg_size / 2; s > 0; s >>= 1) {
        if (tid < s) {
            sharedData[tid] += sharedData[tid + s];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    
    if (tid == 0) {
        partialCom[tg_id] = sharedData[0];
    }
}

kernel void com_finalize_3d(
    device const float3* partialCom [[buffer(0)]],
    device float3* comResult [[buffer(1)]],
    constant uint& numPartialSums [[buffer(2)]],
    constant uint& numNodes [[buffer(3)]],
    threadgroup float3* sharedData [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]])
{
    float3 sum = float3(0.0f);
    for (uint i = tid; i < numPartialSums; i += tg_size) {
        sum += partialCom[i];
    }
    sharedData[tid] = sum;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    
    for (uint s = tg_size / 2; s > 0; s >>= 1) {
        if (tid < s) {
            sharedData[tid] += sharedData[tid + s];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    
    if (tid == 0) {
        comResult[0] = sharedData[0] / float(numNodes);
    }
}

kernel void com_project_3d(
    device float* x [[buffer(0)]],
    device const float3* comResult [[buffer(1)]],
    constant uint& numNodes [[buffer(2)]],
    uint gid [[thread_position_in_grid]])
{
    if (gid >= numNodes) return;
    float3 shift = comResult[0];
    x[3 * gid + 0] -= shift.x;
    x[3 * gid + 1] -= shift.y;
    x[3 * gid + 2] -= shift.z;
}

// Center-of-Mass Projection (1D Fallback)
kernel void com_reduce_1d(
    device const float* x [[buffer(0)]],
    device float* partialCom [[buffer(1)]],
    constant uint& n [[buffer(2)]],
    threadgroup float* sharedData [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint tg_size [[threads_per_threadgroup]])
{
    float val = (gid < n) ? x[gid] : 0.0f;
    sharedData[tid] = val;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint s = tg_size / 2; s > 0; s >>= 1) {
        if (tid < s) sharedData[tid] += sharedData[tid + s];
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (tid == 0) partialCom[tg_id] = sharedData[0];
}

kernel void com_finalize_1d(
    device const float* partialCom [[buffer(0)]],
    device float* comResult [[buffer(1)]],
    constant uint& numPartialSums [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    threadgroup float* sharedData [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]])
{
    float sum = 0.0f;
    for (uint i = tid; i < numPartialSums; i += tg_size) sum += partialCom[i];
    sharedData[tid] = sum;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint s = tg_size / 2; s > 0; s >>= 1) {
        if (tid < s) sharedData[tid] += sharedData[tid + s];
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (tid == 0) comResult[0] = sharedData[0] / float(n);
}

kernel void com_project_1d(
    device float* x [[buffer(0)]],
    device const float* comResult [[buffer(1)]],
    constant uint& n [[buffer(2)]],
    uint gid [[thread_position_in_grid]])
{
    if (gid >= n) return;
    x[gid] -= comResult[0];
}

// ============================================================================
// End-to-End GPU Relaxation (Spring Strain & Inactivity Evaluation Kernel)
// ============================================================================

kernel void evaluate_springs_strain_and_inactivity(
    device const packed_float3* coords [[buffer(0)]],
    device const uint* springIndexA [[buffer(1)]],
    device const uint* springIndexB [[buffer(2)]],
    device const packed_float3* springBoxOffset [[buffer(3)]],
    device const float* springContourLength [[buffer(4)]],
    device uint* springFlag [[buffer(5)]],
    device atomic_uint* flaggedCounters [[buffer(6)]],
    constant float& breakingThreshold [[buffer(7)]],
    constant float& inactiveCutoff [[buffer(8)]],
    constant uint& numSprings [[buffer(9)]],
    constant uint& is2D [[buffer(10)]],
    constant uint& numNodes [[buffer(11)]],
    uint s [[thread_position_in_grid]])
{
    if (s >= numSprings) return;
    uint idxA = springIndexA[s];
    uint idxB = springIndexB[s];
    // detached springs have a negative index
    if (idxA >= numNodes || idxB >= numNodes) {
        springFlag[s] = 0;
        return;
    }

    float3 posA = float3(coords[idxA]);
    float3 posB = float3(coords[idxB]);
    float3 offset = float3(springBoxOffset[s]);
    float3 distVec = (posB - posA) + offset;
    if (is2D != 0) {
        distVec.z = 0.0f;
    }
    float len = length(distVec);
    float contour = springContourLength[s];

    uint flag = 0;
    if (breakingThreshold > 0.0f) {
        float weightedLen = (contour > 0.0f) ? (len / contour) : 0.0f;
        if (weightedLen > breakingThreshold) {
            flag |= 1u;
            atomic_fetch_add_explicit(&flaggedCounters[0], 1, memory_order_relaxed);
        }
    }

    if (inactiveCutoff > 0.0f) {
        float threshold = inactiveCutoff * max(contour, 1.0f);
        if (len <= threshold) {
            flag |= 2u;
            atomic_fetch_add_explicit(&flaggedCounters[1], 1, memory_order_relaxed);
        }
    }

    springFlag[s] = flag;
    if (flag != 0) {
        atomic_fetch_add_explicit(&flaggedCounters[2], 1, memory_order_relaxed);
    }
}
)";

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

  // 1D SpMV Pipelines
  id<MTLComputePipelineState> getSpmvPipe() const { return pipeSpmv; }
  id<MTLComputePipelineState> getSpmvCoopPipe() const { return pipeSpmvCoop; }
  id<MTLComputePipelineState> getSpmvCoopStatelessPipe() const
  {
    return pipeSpmvCoopStateless;
  }
  id<MTLComputePipelineState> getDotPipe() const { return pipeDot; }

  // 3D Block-SpMV Pipelines
  id<MTLComputePipelineState> getSpmm3rhsPipe() const { return pipeSpmm3rhs; }
  id<MTLComputePipelineState> getSpmm3rhs1tStatelessPipe() const
  {
    return pipeSpmm3rhs1tStateless;
  }
  id<MTLComputePipelineState> getSpmm3rhsCoopPipe() const
  {
    return pipeSpmm3rhsCoop;
  }
  id<MTLComputePipelineState> getSpmm3rhsStatelessPipe() const
  {
    return pipeSpmm3rhsStateless;
  }
  id<MTLComputePipelineState> getSpmm3rhsCoop2Pipe() const
  {
    return pipeSpmm3rhsCoop2;
  }
  id<MTLComputePipelineState> getSpmm3rhsCoop2StatelessPipe() const
  {
    return pipeSpmm3rhsCoop2Stateless;
  }
  id<MTLComputePipelineState> getSpmm3rhsCoop4Pipe() const
  {
    return pipeSpmm3rhsCoop4;
  }
  id<MTLComputePipelineState> getSpmm3rhsCoop4StatelessPipe() const
  {
    return pipeSpmm3rhsCoop4Stateless;
  }

  id<MTLComputePipelineState> getAdaptiveSpmm3rhsCoopPipe(
    double avgEntriesPerRow,
    uint32_t& coopWidth) const
  {
    if (avgEntriesPerRow <= 3.8 && pipeSpmm3rhsCoop2) {
      coopWidth = 2;
      return pipeSpmm3rhsCoop2;
    } else if (avgEntriesPerRow <= 7.0 && pipeSpmm3rhsCoop4) {
      coopWidth = 4;
      return pipeSpmm3rhsCoop4;
    } else {
      coopWidth = 8;
      return pipeSpmm3rhsCoop;
    }
  }

  id<MTLComputePipelineState> getAdaptiveSpmm3rhsStatelessPipe(
    double avgEntriesPerRow,
    uint32_t& coopWidth) const
  {
    if (avgEntriesPerRow <= 3.8 && pipeSpmm3rhsCoop2Stateless) {
      coopWidth = 2;
      return pipeSpmm3rhsCoop2Stateless;
    } else if (avgEntriesPerRow <= 7.0 && pipeSpmm3rhsCoop4Stateless) {
      coopWidth = 4;
      return pipeSpmm3rhsCoop4Stateless;
    } else {
      coopWidth = 8;
      return pipeSpmm3rhsStateless;
    }
  }

  // Hybrid degree-aware getters
  id<MTLComputePipelineState> getSpmm3rhsHybridLowCoop2Pipe() const
  {
    return pipeSpmm3rhsHybridLowCoop2;
  }
  id<MTLComputePipelineState> getSpmm3rhsHybridLowCoop2StatelessPipe() const
  {
    return pipeSpmm3rhsHybridLowCoop2Stateless;
  }
  id<MTLComputePipelineState> getSpmm3rhsHybridHighCoop8Pipe() const
  {
    return pipeSpmm3rhsHybridHighCoop8;
  }
  id<MTLComputePipelineState> getSpmm3rhsHybridHighCoop8StatelessPipe() const
  {
    return pipeSpmm3rhsHybridHighCoop8Stateless;
  }
  id<MTLComputePipelineState> getSpmm3rhsHybridHighCoop16StatelessPipe() const
  {
    return pipeSpmm3rhsHybridHighCoop16Stateless;
  }

  id<MTLComputePipelineState> getDot3DPipe() const { return pipeDot3D; }

  // Jacobi Preconditioning Pipelines
  id<MTLComputePipelineState> getExtractInvDiagPipe() const
  {
    return pipeExtractInvDiag;
  }
  id<MTLComputePipelineState> getPcgJacobiDot1DPipe() const
  {
    return pipePcgJacobiDot1D;
  }
  id<MTLComputePipelineState> getPcgJacobiDot3DPipe() const
  {
    return pipePcgJacobiDot3D;
  }
  id<MTLComputePipelineState> getPcgUpdateP1DPipe() const
  {
    return pipePcgUpdateP1D;
  }
  id<MTLComputePipelineState> getPcgUpdateP3DPipe() const
  {
    return pipePcgUpdateP3D;
  }

  // CG pipelines
  id<MTLComputePipelineState> getCgAlphaPipe() const { return pipeCgAlpha; }
  id<MTLComputePipelineState> getCgUpdateXRPipe() const
  {
    return pipeCgUpdateXR;
  }
  id<MTLComputePipelineState> getCgUpdateXR3DPipe() const
  {
    return pipeCgUpdateXR3D;
  }
  id<MTLComputePipelineState> getCgBetaPipe() const { return pipeCgBeta; }
  id<MTLComputePipelineState> getCgUpdatePPipe() const { return pipeCgUpdateP; }

  // COM projection pipelines
  id<MTLComputePipelineState> getComReduce3DPipe() const
  {
    return pipeComReduce3D;
  }
  id<MTLComputePipelineState> getComFinalize3DPipe() const
  {
    return pipeComFinalize3D;
  }
  id<MTLComputePipelineState> getComProject3DPipe() const
  {
    return pipeComProject3D;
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

  // End-to-end Relaxation Pipeline
  id<MTLComputePipelineState> getEvalSpringsPipe() const
  {
    return pipeEvalSprings;
  }

private:
  bool available = false;
  id<MTLDevice> device = nil;
  id<MTLCommandQueue> queue = nil;

  // Pipeline states (1D)
  id<MTLComputePipelineState> pipeSpmv = nil;
  id<MTLComputePipelineState> pipeSpmvCoop = nil;
  id<MTLComputePipelineState> pipeSpmvCoopStateless = nil;
  id<MTLComputePipelineState> pipeDot = nil;

  // Pipeline states (3D Block-SpMV)
  id<MTLComputePipelineState> pipeSpmm3rhs = nil;
  id<MTLComputePipelineState> pipeSpmm3rhs1tStateless = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsCoop = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsStateless = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsCoop2 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsCoop2Stateless = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsCoop4 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsCoop4Stateless = nil;
  id<MTLComputePipelineState> pipeDot3D = nil;

  // Jacobi pipelines
  id<MTLComputePipelineState> pipeExtractInvDiag = nil;
  id<MTLComputePipelineState> pipePcgJacobiDot1D = nil;
  id<MTLComputePipelineState> pipePcgJacobiDot3D = nil;
  id<MTLComputePipelineState> pipePcgUpdateP1D = nil;
  id<MTLComputePipelineState> pipePcgUpdateP3D = nil;

  // CG pipelines
  id<MTLComputePipelineState> pipeCgAlpha = nil;
  id<MTLComputePipelineState> pipeCgUpdateXR = nil;
  id<MTLComputePipelineState> pipeCgUpdateXR3D = nil;
  id<MTLComputePipelineState> pipeCgBeta = nil;
  id<MTLComputePipelineState> pipeCgUpdateP = nil;

  // COM projection pipelines
  id<MTLComputePipelineState> pipeComReduce3D = nil;
  id<MTLComputePipelineState> pipeComFinalize3D = nil;
  id<MTLComputePipelineState> pipeComProject3D = nil;
  id<MTLComputePipelineState> pipeComReduce1D = nil;
  id<MTLComputePipelineState> pipeComFinalize1D = nil;
  id<MTLComputePipelineState> pipeComProject1D = nil;

  // End-to-end Relaxation Pipeline
  id<MTLComputePipelineState> pipeEvalSprings = nil;

  // Hybrid degree-aware SpMM pipelines
  id<MTLComputePipelineState> pipeSpmm3rhsHybridLowCoop2 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsHybridLowCoop2Stateless = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsHybridHighCoop8 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsHybridHighCoop8Stateless = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsHybridHighCoop16Stateless = nil;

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
        newLibraryWithSource:[NSString
                               stringWithUTF8String:metalForceBalanceShaders]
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

      pipeSpmv = make(@"csr_spmv");
      pipeSpmvCoop = make(@"csr_spmv_coop8");
      pipeSpmvCoopStateless = make(@"csr_spmv_coop8_stateless");
      pipeDot = make(@"dot_product");
      pipeSpmm3rhs = make(@"csr_spmm_3rhs");
      pipeSpmm3rhs1tStateless = make(@"csr_spmm_3rhs_1t_stateless");
      pipeSpmm3rhsCoop = make(@"csr_spmm_3rhs_coop8");
      pipeSpmm3rhsStateless = make(@"csr_spmm_3rhs_stateless");
      pipeSpmm3rhsCoop2 = make(@"csr_spmm_3rhs_coop2");
      pipeSpmm3rhsCoop2Stateless = make(@"csr_spmm_3rhs_coop2_stateless");
      pipeSpmm3rhsCoop4 = make(@"csr_spmm_3rhs_coop4");
      pipeSpmm3rhsCoop4Stateless = make(@"csr_spmm_3rhs_coop4_stateless");
      pipeDot3D = make(@"dot_product_3d");
      pipeSpmm3rhsHybridLowCoop2 = make(@"csr_spmm_3rhs_hybrid_low_coop2");
      pipeSpmm3rhsHybridLowCoop2Stateless =
        make(@"csr_spmm_3rhs_hybrid_low_coop2_stateless");
      pipeSpmm3rhsHybridHighCoop8 = make(@"csr_spmm_3rhs_hybrid_high_coop8");
      pipeSpmm3rhsHybridHighCoop8Stateless =
        make(@"csr_spmm_3rhs_hybrid_high_coop8_stateless");
      pipeSpmm3rhsHybridHighCoop16Stateless =
        make(@"csr_spmm_3rhs_hybrid_high_coop16_stateless");
      pipeExtractInvDiag = make(@"extract_inv_diagonal");
      pipePcgJacobiDot1D = make(@"pcg_apply_jacobi_and_dot_1d");
      pipePcgJacobiDot3D = make(@"pcg_apply_jacobi_and_dot_3d");
      pipePcgUpdateP1D = make(@"pcg_update_p_1d");
      pipePcgUpdateP3D = make(@"pcg_update_p_3d");
      pipeCgAlpha = make(@"cg_compute_alpha");
      pipeCgUpdateXR = make(@"cg_update_x_r");
      pipeCgUpdateXR3D = make(@"cg_update_x_r_3d");
      pipeCgBeta = make(@"cg_compute_beta");
      pipeCgUpdateP = make(@"cg_update_p");
      pipeComReduce3D = make(@"com_reduce_3d");
      pipeComFinalize3D = make(@"com_finalize_3d");
      pipeComProject3D = make(@"com_project_3d");
      pipeComReduce1D = make(@"com_reduce_1d");
      pipeComFinalize1D = make(@"com_finalize_1d");
      pipeComProject1D = make(@"com_project_1d");
      pipeEvalSprings = make(@"evaluate_springs_strain_and_inactivity");

      available = allCreated;
    }
  }
};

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

  static size_t growCapacity(const size_t required, const size_t current)
  {
    return std::max(required, current + (current / 2));
  }

  // Persistent Buffer Pooling: Matrix buffers & Fingerprint Cache
  struct MatrixFingerprint
  {
    Eigen::Index rows = 0;
    Eigen::Index cols = 0;
    Eigen::Index nnz = 0;
    uint64_t h1 = 0;
    uint64_t h2 = 0;

    bool operator==(const MatrixFingerprint& other) const
    {
      return rows == other.rows && cols == other.cols && nnz == other.nnz &&
             h1 == other.h1 && h2 == other.h2;
    }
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
      uint64_t bits = 0;
      std::memcpy(&bits, &val, sizeof(bits));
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
      bufInvDiag = newSharedBuffer(newCap * sizeof(float));
      capInvDiag = newCap;
      cachedInvDiagValid = false;
    }
  }

  bool uploadMatrixIfChanged(const Eigen::SparseMatrix<double>& A)
  {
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
    for (size_t i = 0; i <= numRows; ++i) {
      rowPtrsMem[i] = static_cast<uint32_t>(outerPtr[i]);
    }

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

  void ensureInvDiagForMatrix(uint32_t numRows, bool useJacobi)
  {
    if (cachedMatrixValid && cachedInvDiagValid &&
        cachedInvDiagIsJacobi == useJacobi) {
      return;
    }

    if (useJacobi) {
      id<MTLCommandBuffer> cmd = [backend.getQueue() commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:backend.getExtractInvDiagPipe()];
      [enc setBuffer:bufRowPtr offset:0 atIndex:0];
      [enc setBuffer:bufColIdx offset:0 atIndex:1];
      [enc setBuffer:bufValues offset:0 atIndex:2];
      [enc setBuffer:bufInvDiag offset:0 atIndex:3];
      [enc setBytes:&numRows length:sizeof(uint32_t) atIndex:4];
      [enc dispatchThreads:MTLSizeMake(numRows, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(numRows, 256u), 1, 1)];
      [enc endEncoding];
      commitAndWait(cmd);
    } else {
      float* const invDMem = static_cast<float*>([bufInvDiag contents]);
      std::fill_n(invDMem, numRows, 1.0f);
    }

    cachedInvDiagValid = true;
    cachedInvDiagIsJacobi = useJacobi;
  }

  void ensureCommonVectorBuffers(size_t N)
  {
    if (!bufB || capN < N) {
      size_t newCap = growCapacity(N, capN);
      bufB = newSharedBuffer(newCap * sizeof(float));
      bufX = newSharedBuffer(newCap * sizeof(float));
      capN = newCap;
    }
  }

  void uploadCoordinates(const Eigen::VectorXd& coordinates)
  {
    // Metal buffers cannot be empty
    ensureCommonVectorBuffers(
      std::max<size_t>(static_cast<size_t>(coordinates.size()), 1));
    Eigen::Map<Eigen::VectorXf>(static_cast<float*>([bufX contents]),
                                coordinates.size()) = coordinates.cast<float>();
  }

  void ensureCgBuffers(size_t N, size_t numTgs)
  {
    ensureCommonVectorBuffers(N);
    if (!bufR || capCgVectors < N) {
      size_t newCap = growCapacity(N, capCgVectors);
      bufR = newSharedBuffer(newCap * sizeof(float));
      bufP = newSharedBuffer(newCap * sizeof(float));
      bufAp = newSharedBuffer(newCap * sizeof(float));
      bufZ = newSharedBuffer(newCap * sizeof(float));
      capCgVectors = newCap;
    }

    if (!bufPartial || capPartial < numTgs) {
      size_t newCap = growCapacity(numTgs, capPartial);
      bufPartial = newSharedBuffer(newCap * sizeof(float));
      capPartial = newCap;
    }

    if (!bufCGState) {
      bufCGState = newSharedBuffer(sizeof(CGState));
    }
  }

  void ensureComBuffers(size_t numTgs)
  {
    if (!bufComPartial || capComPartial < numTgs) {
      size_t newCap = growCapacity(numTgs, capComPartial);
      bufComPartial = newSharedBuffer(newCap * sizeof(simd_float3));
      capComPartial = newCap;
    }
    if (!bufComResult) {
      bufComResult = newSharedBuffer(sizeof(simd_float3));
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

  // Persistent Buffer Getters
  id<MTLBuffer> getBufRowPtr() const { return bufRowPtr; }
  id<MTLBuffer> getBufColIdx() const { return bufColIdx; }
  id<MTLBuffer> getBufValues() const { return bufValues; }
  id<MTLBuffer> getBufInvDiag() const { return bufInvDiag; }
  id<MTLBuffer> getBufB() const { return bufB; }
  id<MTLBuffer> getBufX() const { return bufX; }

  // CG buffers
  id<MTLBuffer> getBufR() const { return bufR; }
  id<MTLBuffer> getBufP() const { return bufP; }
  id<MTLBuffer> getBufAp() const { return bufAp; }
  id<MTLBuffer> getBufZ() const { return bufZ; }
  id<MTLBuffer> getBufCGState() const { return bufCGState; }

  // Reductions
  id<MTLBuffer> getBufPartial() const { return bufPartial; }
  id<MTLBuffer> getBufComPartial() const { return bufComPartial; }
  id<MTLBuffer> getBufComResult() const { return bufComResult; }

  // Relaxation buffers
  id<MTLBuffer> getBufSpringIndexA() const { return bufSpringIndexA; }
  id<MTLBuffer> getBufSpringIndexB() const { return bufSpringIndexB; }
  id<MTLBuffer> getBufSpringBoxOffset() const { return bufSpringBoxOffset; }
  id<MTLBuffer> getBufSpringContour() const { return bufSpringContour; }
  id<MTLBuffer> getBufSpringFlags() const { return bufSpringFlags; }
  id<MTLBuffer> getBufFlaggedCounters() const { return bufFlaggedCounters; }

  // Encode Center-of-Mass projection onto encoder. Requires a preceding
  // ensureComBuffers(): allocating here could throw with the encoder still
  // open.
  void encodeComProjection(id<MTLComputeCommandEncoder> enc,
                           id<MTLBuffer> bufTarget,
                           uint32_t N)
  {
    uint32_t tg_size = 256;
    if (N % 3 == 0) {
      uint32_t numNodes = N / 3;
      uint32_t num_tgs = (numNodes + tg_size - 1) / tg_size;

      [enc setComputePipelineState:backend.getComReduce3DPipe()];
      [enc setBuffer:bufTarget offset:0 atIndex:0];
      [enc setBuffer:bufComPartial offset:0 atIndex:1];
      [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:2];
      [enc setThreadgroupMemoryLength:sizeof(simd_float3) * tg_size atIndex:0];
      [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
      [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

      [enc setComputePipelineState:backend.getComFinalize3DPipe()];
      [enc setBuffer:bufComPartial offset:0 atIndex:0];
      [enc setBuffer:bufComResult offset:0 atIndex:1];
      [enc setBytes:&num_tgs length:sizeof(uint32_t) atIndex:2];
      [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:3];
      [enc setThreadgroupMemoryLength:sizeof(simd_float3) * tg_size atIndex:0];
      [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
      [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

      [enc setComputePipelineState:backend.getComProject3DPipe()];
      [enc setBuffer:bufTarget offset:0 atIndex:0];
      [enc setBuffer:bufComResult offset:0 atIndex:1];
      [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:2];
      [enc dispatchThreads:MTLSizeMake(numNodes, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(numNodes, 256u), 1, 1)];
      [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
    } else {
      uint32_t num_tgs = (N + tg_size - 1) / tg_size;

      [enc setComputePipelineState:backend.getComReduce1DPipe()];
      [enc setBuffer:bufTarget offset:0 atIndex:0];
      [enc setBuffer:bufComPartial offset:0 atIndex:1];
      [enc setBytes:&N length:sizeof(uint32_t) atIndex:2];
      [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
      [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
      [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

      [enc setComputePipelineState:backend.getComFinalize1DPipe()];
      [enc setBuffer:bufComPartial offset:0 atIndex:0];
      [enc setBuffer:bufComResult offset:0 atIndex:1];
      [enc setBytes:&num_tgs length:sizeof(uint32_t) atIndex:2];
      [enc setBytes:&N length:sizeof(uint32_t) atIndex:3];
      [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
      [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
      [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

      [enc setComputePipelineState:backend.getComProject1DPipe()];
      [enc setBuffer:bufTarget offset:0 atIndex:0];
      [enc setBuffer:bufComResult offset:0 atIndex:1];
      [enc setBytes:&N length:sizeof(uint32_t) atIndex:2];
      [enc dispatchThreads:MTLSizeMake(N, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(N, 256u), 1, 1)];
      [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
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

  void encodeHybridSpmm3rhs(id<MTLComputeCommandEncoder> enc,
                            id<MTLBuffer> inBufX,
                            id<MTLBuffer> outBufY,
                            id<MTLBuffer> stateBuf = nil,
                            uint32_t highCoopWidth = 8)
  {
    if (numLowDegreeRows > 0) {
      id<MTLComputePipelineState> pLow =
        (stateBuf != nil) ? backend.getSpmm3rhsHybridLowCoop2Pipe()
                          : backend.getSpmm3rhsHybridLowCoop2StatelessPipe();
      [enc setComputePipelineState:pLow];
      [enc setBuffer:bufLowDegreeRows offset:0 atIndex:0];
      [enc setBuffer:bufRowPtr offset:0 atIndex:1];
      [enc setBuffer:bufColIdx offset:0 atIndex:2];
      [enc setBuffer:bufValues offset:0 atIndex:3];
      [enc setBuffer:inBufX offset:0 atIndex:4];
      [enc setBuffer:outBufY offset:0 atIndex:5];
      if (stateBuf != nil) {
        [enc setBuffer:stateBuf offset:0 atIndex:6];
        [enc setBytes:&numLowDegreeRows length:sizeof(uint32_t) atIndex:7];
      } else {
        [enc setBytes:&numLowDegreeRows length:sizeof(uint32_t) atIndex:6];
      }
      uint32_t threads = numLowDegreeRows * 2;
      [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(threads, 256u), 1, 1)];
    }

    if (numHighDegreeRows > 0) {
      id<MTLComputePipelineState> pHigh;
      uint32_t effectiveHighWidth = highCoopWidth;
      if (highCoopWidth == 16 && stateBuf == nil &&
          backend.getSpmm3rhsHybridHighCoop16StatelessPipe()) {
        pHigh = backend.getSpmm3rhsHybridHighCoop16StatelessPipe();
      } else {
        effectiveHighWidth = 8;
        pHigh = (stateBuf != nil)
                  ? backend.getSpmm3rhsHybridHighCoop8Pipe()
                  : backend.getSpmm3rhsHybridHighCoop8StatelessPipe();
      }
      [enc setComputePipelineState:pHigh];
      [enc setBuffer:bufHighDegreeRows offset:0 atIndex:0];
      [enc setBuffer:bufRowPtr offset:0 atIndex:1];
      [enc setBuffer:bufColIdx offset:0 atIndex:2];
      [enc setBuffer:bufValues offset:0 atIndex:3];
      [enc setBuffer:inBufX offset:0 atIndex:4];
      [enc setBuffer:outBufY offset:0 atIndex:5];
      if (stateBuf != nil) {
        [enc setBuffer:stateBuf offset:0 atIndex:6];
        [enc setBytes:&numHighDegreeRows length:sizeof(uint32_t) atIndex:7];
      } else {
        [enc setBytes:&numHighDegreeRows length:sizeof(uint32_t) atIndex:6];
      }
      uint32_t threads = numHighDegreeRows * effectiveHighWidth;
      [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(threads, 256u), 1, 1)];
    }
  }

private:
  const MetalFBSBackend& backend;

  // Persistent MTLBuffers
  id<MTLBuffer> bufRowPtr = nil;
  id<MTLBuffer> bufColIdx = nil;
  id<MTLBuffer> bufValues = nil;
  id<MTLBuffer> bufInvDiag = nil;
  id<MTLBuffer> bufB = nil;
  id<MTLBuffer> bufX = nil;

  id<MTLBuffer> bufLowDegreeRows = nil;
  id<MTLBuffer> bufHighDegreeRows = nil;
  size_t capHybridRows = 0;
  uint32_t numLowDegreeRows = 0;
  uint32_t numHighDegreeRows = 0;

  id<MTLBuffer> bufR = nil;
  id<MTLBuffer> bufP = nil;
  id<MTLBuffer> bufAp = nil;
  id<MTLBuffer> bufZ = nil;
  id<MTLBuffer> bufCGState = nil;

  id<MTLBuffer> bufPartial = nil;
  id<MTLBuffer> bufComPartial = nil;
  id<MTLBuffer> bufComResult = nil;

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
  size_t capComPartial = 0;
  size_t capSprings = 0;

  // Matrix fingerprint cache state
  MatrixFingerprint cachedMatrixFp = {};
  bool cachedMatrixValid = false;
  bool cachedInvDiagValid = false;
  bool cachedInvDiagIsJacobi = false;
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

  const Eigen::Matrix<double, Eigen::Dynamic, 3> xMat =
    Eigen::Map<const Eigen::Matrix<double, 3, Eigen::Dynamic>>(
      x.data(), 3, numNodes)
      .transpose();
  Eigen::Map<Eigen::Matrix<double, 3, Eigen::Dynamic>>(y.data(), 3, numNodes)
    .noalias() = (scalarA * xMat).transpose();
  return y;
}

// ============================================================================
// Multi-RHS 3D Block Conjugate Gradient Solver (Fused 3-RHS SpMM + Jacobi PCG)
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
    return relativeResidual(A, b, x) <= tolerance;
  }

  /**
   * @brief Jacobi-preconditioned CG in float32, leaving the solution in the
   * workspace's coordinate buffer.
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
      uint32_t tg_size = 256;
      uint32_t num_tgs = (numNodes + tg_size - 1) / tg_size;
      size_t nnz = static_cast<size_t>(scalarA.nonZeros());

      // 1. Matrix Buffers (N x N scalar Laplacian, cached by fingerprint)
      ws.uploadMatrixIfChanged(scalarA);
      id<MTLBuffer> bufRowPtr = ws.getBufRowPtr();
      id<MTLBuffer> bufColIdx = ws.getBufColIdx();
      id<MTLBuffer> bufValues = ws.getBufValues();
      id<MTLBuffer> bufInvDiag = ws.getBufInvDiag();

      // 2. Vector Buffers (3N floats = numNodes packed_float3)
      ws.ensureCgBuffers(N, num_tgs);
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

      float* bMem = static_cast<float*>([bufB contents]);
      for (uint32_t i = 0; i < N; ++i) {
        bMem[i] = static_cast<float>(b[i]);
      }

      float* xPtr = static_cast<float*>([bufX contents]);
      float* rPtr = static_cast<float*>([bufR contents]);
      float* pPtr = static_cast<float*>([bufP contents]);

      double avgEntriesPerRow =
        static_cast<double>(nnz) / static_cast<double>(numNodes);
      uint32_t coopWidth = 8;
      id<MTLComputePipelineState> pSpmmCoop =
        backend.getAdaptiveSpmm3rhsCoopPipe(avgEntriesPerRow, coopWidth);
      id<MTLComputePipelineState> pSpmmStateless =
        backend.getAdaptiveSpmm3rhsStatelessPipe(avgEntriesPerRow, coopWidth);
      bool useHybridSpmm = false;
      if (avgEntriesPerRow > 3.8 &&
          backend.getSpmm3rhsHybridLowCoop2Pipe() != nil &&
          backend.getSpmm3rhsHybridHighCoop8Pipe() != nil) {
        ws.classifyDegrees(scalarA);
        if (ws.getNumLowDegreeRows() > ws.getNumHighDegreeRows() &&
            ws.getNumHighDegreeRows() > 0) {
          useHybridSpmm = true;
        }
      }
      uint32_t totalSpmvThreads = numNodes * coopWidth;

      // Extract inverse diagonal on GPU (cached per matrix + useJacobi)
      ws.ensureInvDiagForMatrix(numNodes, useJacobi);

      if (initialX.size() == N) {
        for (uint32_t i = 0; i < N; ++i)
          xPtr[i] = static_cast<float>(initialX[i]);

        // r = b - A*x using 3-RHS stateless SpMM
        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        [enc setComputePipelineState:pSpmmStateless];
        [enc setBuffer:bufRowPtr offset:0 atIndex:0];
        [enc setBuffer:bufColIdx offset:0 atIndex:1];
        [enc setBuffer:bufValues offset:0 atIndex:2];
        [enc setBuffer:bufX offset:0 atIndex:3];
        [enc setBuffer:bufAp offset:0 atIndex:4];
        [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
        [enc dispatchThreads:MTLSizeMake(totalSpmvThreads, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        [enc endEncoding];
        commitAndWait(cmd);

        float* apPtr = static_cast<float*>([bufAp contents]);
        for (uint32_t i = 0; i < N; ++i) {
          float val = bMem[i] - apPtr[i];
          rPtr[i] = val;
          pPtr[i] = val;
        }
      } else {
        std::memset(xPtr, 0, sizeof(float) * N);
        std::memcpy(rPtr, bMem, sizeof(float) * N);
        std::memcpy(pPtr, bMem, sizeof(float) * N);
      }

      // Initial preconditioner & rho calculation: z = invDiag * r, rho = dot(r,
      // z)
      {
        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        if (useJacobi) {
          [enc setComputePipelineState:backend.getPcgJacobiDot3DPipe()];
          [enc setBuffer:bufInvDiag offset:0 atIndex:0];
          [enc setBuffer:bufR offset:0 atIndex:1];
          [enc setBuffer:bufZ offset:0 atIndex:2];
          [enc setBuffer:bufPartial offset:0 atIndex:3];
          [enc setBuffer:nil offset:0 atIndex:4];
          [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
          [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        } else {
          [enc setComputePipelineState:backend.getDot3DPipe()];
          [enc setBuffer:bufR offset:0 atIndex:0];
          [enc setBuffer:bufR offset:0 atIndex:1];
          [enc setBuffer:bufPartial offset:0 atIndex:2];
          [enc setBuffer:nil offset:0 atIndex:3];
          [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:4];
          [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        }
        [enc endEncoding];
        commitAndWait(cmd);
      }

      float* parts = static_cast<float*>([bufPartial contents]);
      float initial_rho = 0.0f;
      for (uint32_t i = 0; i < num_tgs; ++i)
        initial_rho += parts[i];

      if (std::abs(initial_rho) < 1e-24f) {
        return { initialX.size() == N ? initialX : Eigen::VectorXd::Zero(N),
                 0 };
      }

      // Copy z to p for initial search direction if Jacobi is enabled
      if (useJacobi) {
        float* zPtr = static_cast<float*>([bufZ contents]);
        std::memcpy(pPtr, zPtr, sizeof(float) * N);
      }

      const double gpuFloat32Tol = std::max(tolerance, 1e-5);
      CGState* statePtr = static_cast<CGState*>([bufState contents]);
      statePtr->iter = 0;
      statePtr->converged = 0;
      statePtr->maxIters = static_cast<uint32_t>(maxIterations);
      statePtr->tolSq = static_cast<float>(gpuFloat32Tol * gpuFloat32Tol);
      statePtr->rho = initial_rho;
      statePtr->initial_rho = initial_rho;

      const uint32_t batchSize = 25;

      // Batched GPU iteration loop
      while (statePtr->converged == 0 && statePtr->iter < statePtr->maxIters) {
        uint32_t remaining = statePtr->maxIters - statePtr->iter;
        uint32_t itersInBatch = std::min(batchSize, remaining);

        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

        for (uint32_t step = 0; step < itersInBatch; ++step) {
          // Step 1: SIMDgroup-Cooperative 3-RHS SpMM Ap = A * p
          if (useHybridSpmm) {
            ws.encodeHybridSpmm3rhs(enc, bufP, bufAp, bufState, 8);
          } else {
            [enc setComputePipelineState:pSpmmCoop];
            [enc setBuffer:bufRowPtr offset:0 atIndex:0];
            [enc setBuffer:bufColIdx offset:0 atIndex:1];
            [enc setBuffer:bufValues offset:0 atIndex:2];
            [enc setBuffer:bufP offset:0 atIndex:3];
            [enc setBuffer:bufAp offset:0 atIndex:4];
            [enc setBuffer:bufState offset:0 atIndex:5];
            [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:6];
            [enc dispatchThreads:MTLSizeMake(totalSpmvThreads, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
          }
          [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

          // Step 2: Dot pAp = dot(p, Ap) (3D)
          [enc setComputePipelineState:backend.getDot3DPipe()];
          [enc setBuffer:bufP offset:0 atIndex:0];
          [enc setBuffer:bufAp offset:0 atIndex:1];
          [enc setBuffer:bufPartial offset:0 atIndex:2];
          [enc setBuffer:bufState offset:0 atIndex:3];
          [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:4];
          [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
          [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

          // Step 3: Compute alpha on GPU
          [enc setComputePipelineState:backend.getCgAlphaPipe()];
          [enc setBuffer:bufPartial offset:0 atIndex:0];
          [enc setBuffer:bufState offset:0 atIndex:1];
          [enc setBytes:&num_tgs length:sizeof(uint32_t) atIndex:2];
          [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
          [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

          // Step 4: Update x += alpha * p, r -= alpha * Ap (3D)
          [enc setComputePipelineState:backend.getCgUpdateXR3DPipe()];
          [enc setBuffer:bufX offset:0 atIndex:0];
          [enc setBuffer:bufR offset:0 atIndex:1];
          [enc setBuffer:bufP offset:0 atIndex:2];
          [enc setBuffer:bufAp offset:0 atIndex:3];
          [enc setBuffer:bufState offset:0 atIndex:4];
          [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
          [enc dispatchThreads:MTLSizeMake(numNodes, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(std::min(numNodes, 256u), 1, 1)];
          [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

          // Step 5: Preconditioning & dot: z = invDiag * r, rho_new = dot(r, z)
          if (useJacobi) {
            [enc setComputePipelineState:backend.getPcgJacobiDot3DPipe()];
            [enc setBuffer:bufInvDiag offset:0 atIndex:0];
            [enc setBuffer:bufR offset:0 atIndex:1];
            [enc setBuffer:bufZ offset:0 atIndex:2];
            [enc setBuffer:bufPartial offset:0 atIndex:3];
            [enc setBuffer:bufState offset:0 atIndex:4];
            [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
            [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
            [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
          } else {
            [enc setComputePipelineState:backend.getDot3DPipe()];
            [enc setBuffer:bufR offset:0 atIndex:0];
            [enc setBuffer:bufR offset:0 atIndex:1];
            [enc setBuffer:bufPartial offset:0 atIndex:2];
            [enc setBuffer:bufState offset:0 atIndex:3];
            [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:4];
            [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
            [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
          }
          [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

          // Step 6: Compute beta and check convergence on GPU
          [enc setComputePipelineState:backend.getCgBetaPipe()];
          [enc setBuffer:bufPartial offset:0 atIndex:0];
          [enc setBuffer:bufState offset:0 atIndex:1];
          [enc setBytes:&num_tgs length:sizeof(uint32_t) atIndex:2];
          [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
          [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

          // Step 7: Update p = z + beta * p (3D)
          [enc setComputePipelineState:backend.getPcgUpdateP3DPipe()];
          [enc setBuffer:bufP offset:0 atIndex:0];
          [enc setBuffer:useJacobi ? bufZ : bufR offset:0 atIndex:1];
          [enc setBuffer:bufState offset:0 atIndex:2];
          [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:3];
          [enc dispatchThreads:MTLSizeMake(numNodes, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(std::min(numNodes, 256u), 1, 1)];
          [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

          // Center-of-Mass Projection every 25 iterations (if enabled)
          if (projectZeroModes && ((statePtr->iter + step + 1) % 25 == 0)) {
            ws.encodeComProjection(enc, bufX, N);
          }
        }

        [enc endEncoding];
        commitAndWait(cmd);
      }

      if (projectZeroModes) {
        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        ws.encodeComProjection(enc, bufX, N);
        [enc endEncoding];
        commitAndWait(cmd);
      }

      const float* const finalXPtr = static_cast<const float*>([bufX contents]);
      return { Eigen::Map<const Eigen::VectorXf>(finalXPtr, N).cast<double>(),
               static_cast<int>(statePtr->iter) };
    }
  }

  /**
   * @brief Solve for the coordinates, which are left in the workspace's
   * coordinate buffer, too.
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
    if (b.isZero(1e-9)) {
      ws.uploadCoordinates(Eigen::VectorXd::Zero(numCoords));
      return { Eigen::VectorXd::Zero(numCoords), 1, true };
    }

    // Pinned Reference Node: algebraically pin node r to fix rigid translation
    // The remaining (N-1)x(N-1) submatrix becomes strictly positive definite,
    // the condition number improves, cutting CG iterations by 20-30%, and
    // eliminating COM sync.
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
    // float32 floor (~1e-5), using exact float64 residuals and normalized RHS
    // defect solves so tight tolerances (1e-9 - 1e-12) converge on GPU.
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
      ws.uploadCoordinates(outcome.x);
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
// General / 1D Solvers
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
  if (b.isZero(1e-9)) {
    iterationsDone = 1;
    return Eigen::VectorXd::Zero(n);
  }

  const MetalFBSBackend& backend = MetalFBSBackend::instance();
  RUNTIME_EXP_IFN(backend.isAvailable(),
                  "Metal GPU backend is not available on this device");

  @autoreleasepool {
    id<MTLCommandQueue> queue = backend.getQueue();
    const MetalFBSWorkspacePool::Lease lease =
      MetalFBSWorkspacePool::instance().acquire();
    MetalFBSWorkspace& ws = *lease;

    uint32_t N = static_cast<uint32_t>(n);
    uint32_t tg_size = 256;
    uint32_t num_tgs = (N + tg_size - 1) / tg_size;

    ws.uploadMatrixIfChanged(A);
    id<MTLBuffer> bufRowPtr = ws.getBufRowPtr();
    id<MTLBuffer> bufColIdx = ws.getBufColIdx();
    id<MTLBuffer> bufValues = ws.getBufValues();
    id<MTLBuffer> bufInvDiag = ws.getBufInvDiag();

    ws.ensureCgBuffers(N, num_tgs);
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

    float* bMem = static_cast<float*>([bufB contents]);
    for (uint32_t i = 0; i < N; ++i) {
      bMem[i] = static_cast<float>(b[i]);
    }

    float* xPtr = static_cast<float*>([bufX contents]);
    float* rPtr = static_cast<float*>([bufR contents]);
    float* pPtr = static_cast<float*>([bufP contents]);

    uint32_t totalSpmvThreads = N * 8;

    // Extract inverse diagonal on GPU (cached per matrix + useJacobi)
    ws.ensureInvDiagForMatrix(N, useJacobi);

    if (initialX.size() == n) {
      for (uint32_t i = 0; i < N; ++i)
        xPtr[i] = static_cast<float>(initialX[i]);

      // r = b - A*x
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:backend.getSpmvCoopStatelessPipe()];
      [enc setBuffer:bufRowPtr offset:0 atIndex:0];
      [enc setBuffer:bufColIdx offset:0 atIndex:1];
      [enc setBuffer:bufValues offset:0 atIndex:2];
      [enc setBuffer:bufX offset:0 atIndex:3];
      [enc setBuffer:bufAp offset:0 atIndex:4];
      [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
      [enc dispatchThreads:MTLSizeMake(totalSpmvThreads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
      [enc endEncoding];
      commitAndWait(cmd);

      float* apPtr = static_cast<float*>([bufAp contents]);
      for (uint32_t i = 0; i < N; ++i) {
        float val = bMem[i] - apPtr[i];
        rPtr[i] = val;
        pPtr[i] = val;
      }
    } else {
      std::memset(xPtr, 0, sizeof(float) * N);
      std::memcpy(rPtr, bMem, sizeof(float) * N);
      std::memcpy(pPtr, bMem, sizeof(float) * N);
    }

    // Initial preconditioner & rho calculation: z = invDiag * r, rho = dot(r,
    // z)
    {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      if (useJacobi) {
        [enc setComputePipelineState:backend.getPcgJacobiDot1DPipe()];
        [enc setBuffer:bufInvDiag offset:0 atIndex:0];
        [enc setBuffer:bufR offset:0 atIndex:1];
        [enc setBuffer:bufZ offset:0 atIndex:2];
        [enc setBuffer:bufPartial offset:0 atIndex:3];
        [enc setBuffer:nil offset:0 atIndex:4];
        [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
        [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
      } else {
        [enc setComputePipelineState:backend.getDotPipe()];
        [enc setBuffer:bufR offset:0 atIndex:0];
        [enc setBuffer:bufR offset:0 atIndex:1];
        [enc setBuffer:bufPartial offset:0 atIndex:2];
        [enc setBuffer:nil offset:0 atIndex:3];
        [enc setBytes:&N length:sizeof(uint32_t) atIndex:4];
        [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
      }
      [enc endEncoding];
      commitAndWait(cmd);
    }

    float* parts = static_cast<float*>([bufPartial contents]);
    float initial_rho = 0.0f;
    for (uint32_t i = 0; i < num_tgs; ++i)
      initial_rho += parts[i];

    if (std::abs(initial_rho) < 1e-24f) {
      iterationsDone = 0;
      return initialX.size() == n ? initialX : Eigen::VectorXd::Zero(n);
    }

    if (useJacobi) {
      float* zPtr = static_cast<float*>([bufZ contents]);
      std::memcpy(pPtr, zPtr, sizeof(float) * N);
    }

    const double gpuFloat32Tol = std::max(tolerance, 1e-5);
    CGState* statePtr = static_cast<CGState*>([bufState contents]);
    statePtr->iter = 0;
    statePtr->converged = 0;
    statePtr->maxIters = static_cast<uint32_t>(maxIterations);
    statePtr->tolSq = static_cast<float>(gpuFloat32Tol * gpuFloat32Tol);
    statePtr->rho = initial_rho;
    statePtr->initial_rho = initial_rho;

    const uint32_t batchSize = 25;

    while (statePtr->converged == 0 && statePtr->iter < statePtr->maxIters) {
      uint32_t remaining = statePtr->maxIters - statePtr->iter;
      uint32_t itersInBatch = std::min(batchSize, remaining);

      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

      for (uint32_t step = 0; step < itersInBatch; ++step) {
        // Step 1: SIMDgroup-Cooperative SpMV Ap = A * p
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
        [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

        // Step 2: Dot pAp = dot(p, Ap)
        [enc setComputePipelineState:backend.getDotPipe()];
        [enc setBuffer:bufP offset:0 atIndex:0];
        [enc setBuffer:bufAp offset:0 atIndex:1];
        [enc setBuffer:bufPartial offset:0 atIndex:2];
        [enc setBuffer:bufState offset:0 atIndex:3];
        [enc setBytes:&N length:sizeof(uint32_t) atIndex:4];
        [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

        // Step 3: Compute alpha on GPU
        [enc setComputePipelineState:backend.getCgAlphaPipe()];
        [enc setBuffer:bufPartial offset:0 atIndex:0];
        [enc setBuffer:bufState offset:0 atIndex:1];
        [enc setBytes:&num_tgs length:sizeof(uint32_t) atIndex:2];
        [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

        // Step 4: Update x += alpha * p, r -= alpha * Ap
        [enc setComputePipelineState:backend.getCgUpdateXRPipe()];
        [enc setBuffer:bufX offset:0 atIndex:0];
        [enc setBuffer:bufR offset:0 atIndex:1];
        [enc setBuffer:bufP offset:0 atIndex:2];
        [enc setBuffer:bufAp offset:0 atIndex:3];
        [enc setBuffer:bufState offset:0 atIndex:4];
        [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
        [enc dispatchThreads:MTLSizeMake(N, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(std::min(N, 256u), 1, 1)];
        [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

        // Step 5: Preconditioning & dot: z = invDiag * r, rho_new = dot(r, z)
        if (useJacobi) {
          [enc setComputePipelineState:backend.getPcgJacobiDot1DPipe()];
          [enc setBuffer:bufInvDiag offset:0 atIndex:0];
          [enc setBuffer:bufR offset:0 atIndex:1];
          [enc setBuffer:bufZ offset:0 atIndex:2];
          [enc setBuffer:bufPartial offset:0 atIndex:3];
          [enc setBuffer:bufState offset:0 atIndex:4];
          [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
          [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        } else {
          [enc setComputePipelineState:backend.getDotPipe()];
          [enc setBuffer:bufR offset:0 atIndex:0];
          [enc setBuffer:bufR offset:0 atIndex:1];
          [enc setBuffer:bufPartial offset:0 atIndex:2];
          [enc setBuffer:bufState offset:0 atIndex:3];
          [enc setBytes:&N length:sizeof(uint32_t) atIndex:4];
          [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        }
        [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

        // Step 6: Compute beta and check convergence on GPU
        [enc setComputePipelineState:backend.getCgBetaPipe()];
        [enc setBuffer:bufPartial offset:0 atIndex:0];
        [enc setBuffer:bufState offset:0 atIndex:1];
        [enc setBytes:&num_tgs length:sizeof(uint32_t) atIndex:2];
        [enc setThreadgroupMemoryLength:sizeof(float) * tg_size atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

        // Step 7: Update p = z + beta * p
        [enc setComputePipelineState:backend.getPcgUpdateP1DPipe()];
        [enc setBuffer:bufP offset:0 atIndex:0];
        [enc setBuffer:useJacobi ? bufZ : bufR offset:0 atIndex:1];
        [enc setBuffer:bufState offset:0 atIndex:2];
        [enc setBytes:&N length:sizeof(uint32_t) atIndex:3];
        [enc dispatchThreads:MTLSizeMake(N, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(std::min(N, 256u), 1, 1)];
        [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

        // Center-of-Mass Projection every 25 iterations (if enabled)
        if (projectZeroModes && ((statePtr->iter + step + 1) % 25 == 0)) {
          ws.encodeComProjection(enc, bufX, N);
        }
      }

      [enc endEncoding];
      commitAndWait(cmd);
    }

    if (projectZeroModes) {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      ws.encodeComProjection(enc, bufX, N);
      [enc endEncoding];
      commitAndWait(cmd);
    }

    iterationsDone = static_cast<int>(statePtr->iter);
    float* finalXPtr = static_cast<float*>([bufX contents]);
    Eigen::VectorXd res(n);
    for (uint32_t i = 0; i < N; ++i) {
      res[i] = static_cast<double>(finalXPtr[i]);
    }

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

  /** Evaluate the springs between the coordinates held by the workspace. */
  SpringEvaluationResult evaluateSpringsInWorkspace(
    MetalFBSWorkspace& ws,
    const uint32_t numNodes,
    const SpringRelaxationData& springData)
  {
    SpringEvaluationResult result;
    result.springFlags.resize(springData.numSprings, 0);
    if (springData.numSprings == 0) {
      return result;
    }

    const MetalFBSBackend& backend = MetalFBSBackend::instance();
    @autoreleasepool {
      id<MTLCommandQueue> queue = backend.getQueue();
      uint32_t S = static_cast<uint32_t>(springData.numSprings);

      ws.ensureSpringBuffers(S);
      id<MTLBuffer> bufCoords = ws.getBufX();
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
      [enc setComputePipelineState:backend.getEvalSpringsPipe()];
      [enc setBuffer:bufCoords offset:0 atIndex:0];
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
        uint32_t* flagsMem = static_cast<uint32_t*>([bufFlags contents]);
        for (size_t s = 0; s < springData.numSprings; ++s) {
          result.springFlags[s] = flagsMem[s];
        }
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
  lease->uploadCoordinates(coordinates);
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

    ws.ensureCgBuffers(N, (numNodes + tg_size - 1) / tg_size);
    id<MTLBuffer> bufX = ws.getBufX();
    id<MTLBuffer> bufAp = ws.getBufAp();

    float* xPtr = static_cast<float*>([bufX contents]);
    for (uint32_t i = 0; i < N; ++i) {
      xPtr[i] = static_cast<float>(x[i]);
    }

    id<MTLComputePipelineState> pipe = nil;
    uint32_t width = coopWidth;
    if (width == 0) {
      double avgEntries =
        static_cast<double>(scalarA.nonZeros()) / static_cast<double>(numNodes);
      pipe = backend.getAdaptiveSpmm3rhsStatelessPipe(avgEntries, width);
    } else if (width == 2) {
      pipe = backend.getSpmm3rhsCoop2StatelessPipe();
    } else if (width == 4) {
      pipe = backend.getSpmm3rhsCoop4StatelessPipe();
    } else {
      width = 8;
      pipe = backend.getSpmm3rhsStatelessPipe();
    }

    uint32_t totalSpmvThreads = numNodes * width;
    id<MTLCommandBuffer> cmd = [queue commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
    [enc setComputePipelineState:pipe];
    [enc setBuffer:bufRowPtr offset:0 atIndex:0];
    [enc setBuffer:bufColIdx offset:0 atIndex:1];
    [enc setBuffer:bufValues offset:0 atIndex:2];
    [enc setBuffer:bufX offset:0 atIndex:3];
    [enc setBuffer:bufAp offset:0 atIndex:4];
    [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
    [enc dispatchThreads:MTLSizeMake(totalSpmvThreads, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
    [enc endEncoding];
    commitAndWait(cmd);

    float* apPtr = static_cast<float*>([bufAp contents]);
    Eigen::VectorXd y(N);
    for (uint32_t i = 0; i < N; ++i) {
      y[i] = static_cast<double>(apPtr[i]);
    }
    return y;
  }
}

Eigen::VectorXd
spmvMetal3D(const Eigen::SparseMatrix<double>& scalarA,
            const Eigen::VectorXd& x)
{
  return spmvMetal3DCoop(scalarA, x, 0);
}

CoopBenchmarkResult
benchmarkCoopWidthsMetal(const Eigen::SparseMatrix<double>& scalarA,
                         int numRepetitions)
{
  CoopBenchmarkResult res;
  uint32_t numNodes = static_cast<uint32_t>(scalarA.rows());
  uint32_t N = numNodes * 3;
  Eigen::VectorXd x = Eigen::VectorXd::Random(N);

  const MetalFBSBackend& backend = MetalFBSBackend::instance();
  if (!backend.isAvailable())
    return res;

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

    ws.ensureCgBuffers(N, (numNodes + tg_size - 1) / tg_size);
    id<MTLBuffer> bufX = ws.getBufX();
    id<MTLBuffer> bufAp = ws.getBufAp();
    float* xPtr = static_cast<float*>([bufX contents]);
    for (uint32_t i = 0; i < N; ++i)
      xPtr[i] = static_cast<float>(x[i]);

    auto measureWidth = [&](id<MTLComputePipelineState> pipe,
                            uint32_t width) -> double {
      uint32_t threads = numNodes * width;
      // Warmup
      for (int i = 0; i < 5; ++i) {
        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        [enc setComputePipelineState:pipe];
        [enc setBuffer:bufRowPtr offset:0 atIndex:0];
        [enc setBuffer:bufColIdx offset:0 atIndex:1];
        [enc setBuffer:bufValues offset:0 atIndex:2];
        [enc setBuffer:bufX offset:0 atIndex:3];
        [enc setBuffer:bufAp offset:0 atIndex:4];
        [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
        [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        [enc endEncoding];
        commitAndWait(cmd);
      }

      auto t0 = std::chrono::high_resolution_clock::now();
      for (int i = 0; i < numRepetitions; ++i) {
        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        [enc setComputePipelineState:pipe];
        [enc setBuffer:bufRowPtr offset:0 atIndex:0];
        [enc setBuffer:bufColIdx offset:0 atIndex:1];
        [enc setBuffer:bufValues offset:0 atIndex:2];
        [enc setBuffer:bufX offset:0 atIndex:3];
        [enc setBuffer:bufAp offset:0 atIndex:4];
        [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
        [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        [enc endEncoding];
        commitAndWait(cmd);
      }
      auto t1 = std::chrono::high_resolution_clock::now();
      return std::chrono::duration<double, std::milli>(t1 - t0).count();
    };

    res.timeCoop2_ms = measureWidth(backend.getSpmm3rhsCoop2StatelessPipe(), 2);
    res.timeCoop4_ms = measureWidth(backend.getSpmm3rhsCoop4StatelessPipe(), 4);
    res.timeCoop8_ms = measureWidth(backend.getSpmm3rhsStatelessPipe(), 8);
    res.speedupCoop2Vs8 = res.timeCoop8_ms / std::max(res.timeCoop2_ms, 1e-6);
    res.speedupCoop4Vs8 = res.timeCoop8_ms / std::max(res.timeCoop4_ms, 1e-6);
    return res;
  }
}

Eigen::VectorXd
spmvMetal(const Eigen::SparseMatrix<double>& A, const Eigen::VectorXd& x)
{
  uint32_t N = static_cast<uint32_t>(A.rows());
  RUNTIME_EXP_IFN(static_cast<size_t>(x.size()) == static_cast<size_t>(N),
                  "Vector x size must equal A.rows()");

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

    ws.ensureCgBuffers(N, (N + tg_size - 1) / tg_size);
    id<MTLBuffer> bufX = ws.getBufX();
    id<MTLBuffer> bufAp = ws.getBufAp();

    float* xPtr = static_cast<float*>([bufX contents]);
    for (uint32_t i = 0; i < N; ++i) {
      xPtr[i] = static_cast<float>(x[i]);
    }

    uint32_t totalSpmvThreads = N * 8;
    id<MTLCommandBuffer> cmd = [queue commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
    [enc setComputePipelineState:backend.getSpmvCoopStatelessPipe()];
    [enc setBuffer:bufRowPtr offset:0 atIndex:0];
    [enc setBuffer:bufColIdx offset:0 atIndex:1];
    [enc setBuffer:bufValues offset:0 atIndex:2];
    [enc setBuffer:bufX offset:0 atIndex:3];
    [enc setBuffer:bufAp offset:0 atIndex:4];
    [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
    [enc dispatchThreads:MTLSizeMake(totalSpmvThreads, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
    [enc endEncoding];
    commitAndWait(cmd);

    float* apPtr = static_cast<float*>([bufAp contents]);
    Eigen::VectorXd y(N);
    for (uint32_t i = 0; i < N; ++i) {
      y[i] = static_cast<double>(apPtr[i]);
    }
    return y;
  }
}

SpmvBenchmarkResult
benchmarkSpMVMetal(const Eigen::SparseMatrix<double>& scalarA,
                   const Eigen::SparseMatrix<double>& fullA,
                   int numRepetitions)
{
  SpmvBenchmarkResult result;
  uint32_t numNodes = static_cast<uint32_t>(scalarA.rows());
  uint32_t N = numNodes * 3;
  size_t nnz3D = static_cast<size_t>(scalarA.nonZeros());
  size_t nnzFull = static_cast<size_t>(fullA.nonZeros());

  result.memory3D_bytes = sizeof(uint32_t) * (numNodes + 1) +
                          (sizeof(uint32_t) + sizeof(float)) * nnz3D;
  result.memoryFull_bytes =
    sizeof(uint32_t) * (N + 1) + (sizeof(uint32_t) + sizeof(float)) * nnzFull;
  result.bandwidthReductionRatio =
    static_cast<double>(result.memoryFull_bytes) /
    static_cast<double>(result.memory3D_bytes);

  const MetalFBSBackend& backend = MetalFBSBackend::instance();
  if (!backend.isAvailable())
    return result;

  @autoreleasepool {
    id<MTLCommandQueue> queue = backend.getQueue();
    const MetalFBSWorkspacePool::Lease lease =
      MetalFBSWorkspacePool::instance().acquire();
    MetalFBSWorkspace& ws = *lease;
    uint32_t tg_size = 256;

    // 1. Benchmark 3D Block-SpMV (using adaptive coop width as in production)
    ws.uploadMatrixIfChanged(scalarA);
    id<MTLBuffer> bufRowPtr3D = ws.getBufRowPtr();
    id<MTLBuffer> bufColIdx3D = ws.getBufColIdx();
    id<MTLBuffer> bufValues3D = ws.getBufValues();
    ws.ensureCgBuffers(N, (numNodes + tg_size - 1) / tg_size);
    id<MTLBuffer> bufX = ws.getBufX();
    id<MTLBuffer> bufAp = ws.getBufAp();
    float* xPtr = static_cast<float*>([bufX contents]);
    for (uint32_t i = 0; i < N; ++i)
      xPtr[i] = 1.0f;

    const double avgEntries3D =
      (numNodes > 0)
        ? (static_cast<double>(nnz3D) / static_cast<double>(numNodes))
        : 1.0;
    uint32_t width3D = 8;
    id<MTLComputePipelineState> pipe3D =
      backend.getAdaptiveSpmm3rhsStatelessPipe(avgEntries3D, width3D);

    // Warmup 3D (batched dispatches to stabilize GPU clocks)
    {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:pipe3D];
      [enc setBuffer:bufRowPtr3D offset:0 atIndex:0];
      [enc setBuffer:bufColIdx3D offset:0 atIndex:1];
      [enc setBuffer:bufValues3D offset:0 atIndex:2];
      [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
      for (int w = 0; w < 25; ++w) {
        id<MTLBuffer> inBuf = (w % 2 == 0) ? bufX : bufAp;
        id<MTLBuffer> outBuf = (w % 2 == 0) ? bufAp : bufX;
        [enc setBuffer:inBuf offset:0 atIndex:3];
        [enc setBuffer:outBuf offset:0 atIndex:4];
        [enc dispatchThreads:MTLSizeMake(numNodes * width3D, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
      }
      [enc endEncoding];
      commitAndWait(cmd);
    }

    auto start3D = std::chrono::high_resolution_clock::now();
    id<MTLCommandBuffer> cmd3D = [queue commandBuffer];
    id<MTLComputeCommandEncoder> enc3D = [cmd3D computeCommandEncoder];
    [enc3D setComputePipelineState:pipe3D];
    [enc3D setBuffer:bufRowPtr3D offset:0 atIndex:0];
    [enc3D setBuffer:bufColIdx3D offset:0 atIndex:1];
    [enc3D setBuffer:bufValues3D offset:0 atIndex:2];
    [enc3D setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
    for (int rep = 0; rep < numRepetitions; ++rep) {
      id<MTLBuffer> inBuf = (rep % 2 == 0) ? bufX : bufAp;
      id<MTLBuffer> outBuf = (rep % 2 == 0) ? bufAp : bufX;
      [enc3D setBuffer:inBuf offset:0 atIndex:3];
      [enc3D setBuffer:outBuf offset:0 atIndex:4];
      [enc3D dispatchThreads:MTLSizeMake(numNodes * width3D, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
      [enc3D memoryBarrierWithScope:MTLBarrierScopeBuffers];
    }
    [enc3D endEncoding];
    commitAndWait(cmd3D);
    auto end3D = std::chrono::high_resolution_clock::now();
    const double gpuStart3D = [cmd3D GPUStartTime];
    const double gpuEnd3D = [cmd3D GPUEndTime];
    result.time3D_ms =
      (gpuEnd3D > gpuStart3D)
        ? ((gpuEnd3D - gpuStart3D) * 1000.0)
        : std::chrono::duration<double, std::milli>(end3D - start3D).count();

    // 2. Benchmark Full 3Nx3N SpMV
    ws.uploadMatrixIfChanged(fullA);
    id<MTLBuffer> bufRowPtrFull = ws.getBufRowPtr();
    id<MTLBuffer> bufColIdxFull = ws.getBufColIdx();
    id<MTLBuffer> bufValuesFull = ws.getBufValues();
    ws.ensureCgBuffers(N, (N + tg_size - 1) / tg_size);

    // Warmup Full
    {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:backend.getSpmvCoopStatelessPipe()];
      [enc setBuffer:bufRowPtrFull offset:0 atIndex:0];
      [enc setBuffer:bufColIdxFull offset:0 atIndex:1];
      [enc setBuffer:bufValuesFull offset:0 atIndex:2];
      [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
      for (int w = 0; w < 25; ++w) {
        id<MTLBuffer> inBuf = (w % 2 == 0) ? bufX : bufAp;
        id<MTLBuffer> outBuf = (w % 2 == 0) ? bufAp : bufX;
        [enc setBuffer:inBuf offset:0 atIndex:3];
        [enc setBuffer:outBuf offset:0 atIndex:4];
        [enc dispatchThreads:MTLSizeMake(N * 8, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
      }
      [enc endEncoding];
      commitAndWait(cmd);
    }

    auto startFull = std::chrono::high_resolution_clock::now();
    id<MTLCommandBuffer> cmdFull = [queue commandBuffer];
    id<MTLComputeCommandEncoder> encFull = [cmdFull computeCommandEncoder];
    [encFull setComputePipelineState:backend.getSpmvCoopStatelessPipe()];
    [encFull setBuffer:bufRowPtrFull offset:0 atIndex:0];
    [encFull setBuffer:bufColIdxFull offset:0 atIndex:1];
    [encFull setBuffer:bufValuesFull offset:0 atIndex:2];
    [encFull setBytes:&N length:sizeof(uint32_t) atIndex:5];
    for (int rep = 0; rep < numRepetitions; ++rep) {
      id<MTLBuffer> inBuf = (rep % 2 == 0) ? bufX : bufAp;
      id<MTLBuffer> outBuf = (rep % 2 == 0) ? bufAp : bufX;
      [encFull setBuffer:inBuf offset:0 atIndex:3];
      [encFull setBuffer:outBuf offset:0 atIndex:4];
      [encFull dispatchThreads:MTLSizeMake(N * 8, 1, 1)
         threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
      [encFull memoryBarrierWithScope:MTLBarrierScopeBuffers];
    }
    [encFull endEncoding];
    commitAndWait(cmdFull);
    auto endFull = std::chrono::high_resolution_clock::now();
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
  if (numNodes == 0)
    return Eigen::VectorXd::Zero(0);

  const MetalFBSBackend& backend = MetalFBSBackend::instance();
  RUNTIME_EXP_IFN(backend.isAvailable(), "Metal GPU backend is not available");

  @autoreleasepool {
    id<MTLCommandQueue> queue = backend.getQueue();
    const MetalFBSWorkspacePool::Lease lease =
      MetalFBSWorkspacePool::instance().acquire();
    MetalFBSWorkspace& ws = *lease;

    ws.uploadMatrixIfChanged(scalarA);
    ws.classifyDegrees(scalarA);

    ws.ensureCommonVectorBuffers(N);
    id<MTLBuffer> bufIn = ws.getBufB();
    id<MTLBuffer> bufOut = ws.getBufX();

    float* inMem = static_cast<float*>([bufIn contents]);
    for (uint32_t i = 0; i < N; ++i)
      inMem[i] = static_cast<float>(x[i]);

    id<MTLCommandBuffer> cmd = [queue commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
    ws.encodeHybridSpmm3rhs(enc, bufIn, bufOut, nil, highCoopWidth);
    [enc endEncoding];
    commitAndWait(cmd);

    float* outMem = static_cast<float*>([bufOut contents]);
    Eigen::VectorXd y(N);
    for (uint32_t i = 0; i < N; ++i)
      y[i] = static_cast<double>(outMem[i]);
    return y;
  }
}

HybridBenchmarkResult
benchmarkHybridSpMVMetal(const Eigen::SparseMatrix<double>& scalarA,
                         int numRepetitions)
{
  HybridBenchmarkResult res;
  Eigen::Index numNodesIndex = scalarA.rows();
  uint32_t numNodes = static_cast<uint32_t>(numNodesIndex);
  uint32_t N = numNodes * 3;
  if (numNodes == 0)
    return res;

  const MetalFBSBackend& backend = MetalFBSBackend::instance();
  RUNTIME_EXP_IFN(backend.isAvailable(), "Metal GPU backend is not available");

  @autoreleasepool {
    id<MTLCommandQueue> queue = backend.getQueue();
    const MetalFBSWorkspacePool::Lease lease =
      MetalFBSWorkspacePool::instance().acquire();
    MetalFBSWorkspace& ws = *lease;

    ws.uploadMatrixIfChanged(scalarA);
    ws.classifyDegrees(scalarA);
    res.numLowDegreeRows = ws.getNumLowDegreeRows();
    res.numHighDegreeRows = ws.getNumHighDegreeRows();

    id<MTLBuffer> bufRowPtr = ws.getBufRowPtr();
    id<MTLBuffer> bufColIdx = ws.getBufColIdx();
    id<MTLBuffer> bufValues = ws.getBufValues();

    ws.ensureCommonVectorBuffers(N);
    id<MTLBuffer> bufIn = ws.getBufB();
    id<MTLBuffer> bufOut = ws.getBufX();

    float* inMem = static_cast<float*>([bufIn contents]);
    for (uint32_t i = 0; i < N; ++i)
      inMem[i] = 1.0f;

    // Warmup
    for (int rep = 0; rep < 5; ++rep) {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      ws.encodeHybridSpmm3rhs(enc, bufIn, bufOut, nil, 8);
      [enc endEncoding];
      commitAndWait(cmd);
    }

    uint32_t tg_size = 256;

    // Benchmark Coop2
    auto start2 = std::chrono::high_resolution_clock::now();
    for (int rep = 0; rep < numRepetitions; ++rep) {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:backend.getSpmm3rhsCoop2StatelessPipe()];
      [enc setBuffer:bufRowPtr offset:0 atIndex:0];
      [enc setBuffer:bufColIdx offset:0 atIndex:1];
      [enc setBuffer:bufValues offset:0 atIndex:2];
      [enc setBuffer:bufIn offset:0 atIndex:3];
      [enc setBuffer:bufOut offset:0 atIndex:4];
      [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
      uint32_t threads = numNodes * 2;
      [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(threads, tg_size), 1, 1)];
      [enc endEncoding];
      commitAndWait(cmd);
    }
    auto end2 = std::chrono::high_resolution_clock::now();
    res.timeCoop2_ms =
      std::chrono::duration<double, std::milli>(end2 - start2).count() /
      numRepetitions;

    // Benchmark Coop8
    auto start8 = std::chrono::high_resolution_clock::now();
    for (int rep = 0; rep < numRepetitions; ++rep) {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:backend.getSpmm3rhsStatelessPipe()];
      [enc setBuffer:bufRowPtr offset:0 atIndex:0];
      [enc setBuffer:bufColIdx offset:0 atIndex:1];
      [enc setBuffer:bufValues offset:0 atIndex:2];
      [enc setBuffer:bufIn offset:0 atIndex:3];
      [enc setBuffer:bufOut offset:0 atIndex:4];
      [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
      uint32_t threads = numNodes * 8;
      [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(threads, tg_size), 1, 1)];
      [enc endEncoding];
      commitAndWait(cmd);
    }
    auto end8 = std::chrono::high_resolution_clock::now();
    res.timeCoop8_ms =
      std::chrono::duration<double, std::milli>(end8 - start8).count() /
      numRepetitions;

    // Benchmark Hybrid
    auto startH = std::chrono::high_resolution_clock::now();
    for (int rep = 0; rep < numRepetitions; ++rep) {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      ws.encodeHybridSpmm3rhs(enc, bufIn, bufOut, nil, 8);
      [enc endEncoding];
      commitAndWait(cmd);
    }
    auto endH = std::chrono::high_resolution_clock::now();
    res.timeHybrid_ms =
      std::chrono::duration<double, std::milli>(endH - startH).count() /
      numRepetitions;

    res.speedupHybridVs8 =
      (res.timeHybrid_ms > 0.0) ? (res.timeCoop8_ms / res.timeHybrid_ms) : 1.0;
    return res;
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
  // Evaluates the coordinates the solve left in the leased workspace (no
  // coordinate roundtrip to the CPU)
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
