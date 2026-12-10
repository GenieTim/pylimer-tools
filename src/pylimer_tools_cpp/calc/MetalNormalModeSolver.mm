#include "MetalNormalModeSolver.h"
#include "../utils/utilityMacros.h"

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

#ifndef M_PI
#define M_PI 3.1415926535897932384626433
#endif

namespace pylimer_tools::calc {

static const char* metalShaders = R"(
#include <metal_stdlib>
using namespace metal;

struct Float8 {
    float4 lo;
    float4 hi;
};

// MARK: - Two-level simd_sum reduction helpers

inline float tg_reduce_sum_f1(
    float val,
    threadgroup float* shared,
    uint simd_lane_id,
    uint simd_group_id,
    uint num_simd_groups,
    uint simd_width)
{
    val = simd_sum(val);
    if (simd_lane_id == 0) {
        shared[simd_group_id] = val;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    float total = 0.0f;
    if (simd_group_id == 0) {
        for (uint i = simd_lane_id; i < num_simd_groups; i += simd_width) {
            total += shared[i];
        }
        total = simd_sum(total);
    }
    return total;
}

inline float4 tg_reduce_sum_f4(
    float4 val,
    threadgroup float4* shared,
    uint simd_lane_id,
    uint simd_group_id,
    uint num_simd_groups,
    uint simd_width)
{
    val = simd_sum(val);
    if (simd_lane_id == 0) {
        shared[simd_group_id] = val;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    float4 total = float4(0.0f);
    if (simd_group_id == 0) {
        for (uint i = simd_lane_id; i < num_simd_groups; i += simd_width) {
            total += shared[i];
        }
        total = simd_sum(total);
    }
    return total;
}

// MARK: - KPM (Kernel Polynomial Method) Kernels (B=1)

kernel void kpm_step_first(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float* u0 [[buffer(3)]],
    device float* u1 [[buffer(4)]],
    constant float& c [[buffer(5)]],
    constant float& w [[buffer(6)]],
    constant uint& n [[buffer(7)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float y = 0.0f;
    for (uint k = start; k < end; ++k) {
        y += values[k] * u0[col_indices[k]];
    }
    u1[row] = (y - c * u0[row]) / w;
}

kernel void kpm_step_recurrence(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float* u_curr [[buffer(3)]],
    device const float* u_prev [[buffer(4)]],
    device float* u_next [[buffer(5)]],
    constant float& c [[buffer(6)]],
    constant float& w [[buffer(7)]],
    constant uint& n [[buffer(8)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float y = 0.0f;
    for (uint k = start; k < end; ++k) {
        y += values[k] * u_curr[col_indices[k]];
    }
    u_next[row] = (2.0f / w) * (y - c * u_curr[row]) - u_prev[row];
}

kernel void kpm_dot(
    device const float* v [[buffer(0)]],
    device const float* u [[buffer(1)]],
    device float* partialSums [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float shared[32];
    float val = (gid < n) ? (v[gid] * u[gid]) : 0.0f;
    float total = tg_reduce_sum_f1(
        val, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        partialSums[tg_id] = total;
    }
}

kernel void kpm_dot_pair(
    device const float* a [[buffer(0)]],
    device const float* b [[buffer(1)]],
    device float* partialSelf [[buffer(2)]],
    device float* partialCross [[buffer(3)]],
    constant uint& n [[buffer(4)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float sharedSelf[32];
    threadgroup float sharedCross[32];
    float va = (gid < n) ? a[gid] : 0.0f;
    float vb = (gid < n) ? b[gid] : 0.0f;
    float totalSelf = tg_reduce_sum_f1(
        va * va, sharedSelf, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    float totalCross = tg_reduce_sum_f1(
        va * vb, sharedCross, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        partialSelf[tg_id] = totalSelf;
        partialCross[tg_id] = totalCross;
    }
}

// MARK: - Batched KPM Kernels (B=4 using native float4)

kernel void kpm_step_first_b4(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float4* u0 [[buffer(3)]],
    device float4* u1 [[buffer(4)]],
    constant float& c [[buffer(5)]],
    constant float& w [[buffer(6)]],
    constant uint& n [[buffer(7)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float4 y = float4(0.0f);
    for (uint k = start; k < end; ++k) {
        y += values[k] * u0[col_indices[k]];
    }
    u1[row] = (y - c * u0[row]) / w;
}

kernel void kpm_step_recurrence_b4(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float4* u_curr [[buffer(3)]],
    device const float4* u_prev [[buffer(4)]],
    device float4* u_next [[buffer(5)]],
    constant float& c [[buffer(6)]],
    constant float& w [[buffer(7)]],
    constant uint& n [[buffer(8)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float4 y = float4(0.0f);
    for (uint k = start; k < end; ++k) {
        y += values[k] * u_curr[col_indices[k]];
    }
    u_next[row] = (2.0f / w) * (y - c * u_curr[row]) - u_prev[row];
}

kernel void kpm_dot_b4(
    device const float4* v [[buffer(0)]],
    device const float4* u [[buffer(1)]],
    device float4* partialSums [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float4 shared[32];
    float4 val = (gid < n) ? (v[gid] * u[gid]) : float4(0.0f);
    float4 total = tg_reduce_sum_f4(
        val, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        partialSums[tg_id] = total;
    }
}

kernel void kpm_dot_pair_b4(
    device const float4* a [[buffer(0)]],
    device const float4* b [[buffer(1)]],
    device float4* partialSelf [[buffer(2)]],
    device float4* partialCross [[buffer(3)]],
    constant uint& n [[buffer(4)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float4 sharedSelf[32];
    threadgroup float4 sharedCross[32];
    float4 va = (gid < n) ? a[gid] : float4(0.0f);
    float4 vb = (gid < n) ? b[gid] : float4(0.0f);
    float4 totalSelf = tg_reduce_sum_f4(
        va * va, sharedSelf, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    float4 totalCross = tg_reduce_sum_f4(
        va * vb, sharedCross, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        partialSelf[tg_id] = totalSelf;
        partialCross[tg_id] = totalCross;
    }
}

// MARK: - Batched KPM Kernels (B=8 using Float8)

kernel void kpm_step_first_b8(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const Float8* u0 [[buffer(3)]],
    device Float8* u1 [[buffer(4)]],
    constant float& c [[buffer(5)]],
    constant float& w [[buffer(6)]],
    constant uint& n [[buffer(7)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float4 y_lo = float4(0.0f);
    float4 y_hi = float4(0.0f);
    for (uint k = start; k < end; ++k) {
        float val = values[k];
        Float8 u = u0[col_indices[k]];
        y_lo += val * u.lo;
        y_hi += val * u.hi;
    }
    Float8 u0_row = u0[row];
    Float8 res;
    res.lo = (y_lo - c * u0_row.lo) / w;
    res.hi = (y_hi - c * u0_row.hi) / w;
    u1[row] = res;
}

kernel void kpm_step_recurrence_b8(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const Float8* u_curr [[buffer(3)]],
    device const Float8* u_prev [[buffer(4)]],
    device Float8* u_next [[buffer(5)]],
    constant float& c [[buffer(6)]],
    constant float& w [[buffer(7)]],
    constant uint& n [[buffer(8)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float4 y_lo = float4(0.0f);
    float4 y_hi = float4(0.0f);
    for (uint k = start; k < end; ++k) {
        float val = values[k];
        Float8 u = u_curr[col_indices[k]];
        y_lo += val * u.lo;
        y_hi += val * u.hi;
    }
    Float8 uc = u_curr[row];
    Float8 up = u_prev[row];
    Float8 res;
    res.lo = (2.0f / w) * (y_lo - c * uc.lo) - up.lo;
    res.hi = (2.0f / w) * (y_hi - c * uc.hi) - up.hi;
    u_next[row] = res;
}

kernel void kpm_dot_b8(
    device const Float8* v [[buffer(0)]],
    device const Float8* u [[buffer(1)]],
    device Float8* partialSums [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float4 sharedLo[32];
    threadgroup float4 sharedHi[32];
    float4 valLo = float4(0.0f);
    float4 valHi = float4(0.0f);
    if (gid < n) {
        Float8 vg = v[gid];
        Float8 ug = u[gid];
        valLo = vg.lo * ug.lo;
        valHi = vg.hi * ug.hi;
    }
    float4 totalLo = tg_reduce_sum_f4(
        valLo, sharedLo, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    float4 totalHi = tg_reduce_sum_f4(
        valHi, sharedHi, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        Float8 out;
        out.lo = totalLo;
        out.hi = totalHi;
        partialSums[tg_id] = out;
    }
}

kernel void kpm_dot_pair_b8(
    device const Float8* a [[buffer(0)]],
    device const Float8* b [[buffer(1)]],
    device Float8* partialSelf [[buffer(2)]],
    device Float8* partialCross [[buffer(3)]],
    constant uint& n [[buffer(4)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float4 sharedSelfLo[32];
    threadgroup float4 sharedSelfHi[32];
    threadgroup float4 sharedCrossLo[32];
    threadgroup float4 sharedCrossHi[32];
    float4 vaLo = float4(0.0f);
    float4 vaHi = float4(0.0f);
    float4 vbLo = float4(0.0f);
    float4 vbHi = float4(0.0f);
    if (gid < n) {
        Float8 va = a[gid];
        Float8 vb = b[gid];
        vaLo = va.lo;
        vaHi = va.hi;
        vbLo = vb.lo;
        vbHi = vb.hi;
    }
    float4 totalSelfLo = tg_reduce_sum_f4(
        vaLo * vaLo, sharedSelfLo, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    float4 totalSelfHi = tg_reduce_sum_f4(
        vaHi * vaHi, sharedSelfHi, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    float4 totalCrossLo = tg_reduce_sum_f4(
        vaLo * vbLo, sharedCrossLo, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    float4 totalCrossHi = tg_reduce_sum_f4(
        vaHi * vbHi, sharedCrossHi, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        Float8 outSelf;
        outSelf.lo = totalSelfLo;
        outSelf.hi = totalSelfHi;
        partialSelf[tg_id] = outSelf;

        Float8 outCross;
        outCross.lo = totalCrossLo;
        outCross.hi = totalCrossHi;
        partialCross[tg_id] = outCross;
    }
}

// MARK: - Batched SLQ (Lanczos) Kernels (B=1)

kernel void slq_spmm_sub(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float* q_curr [[buffer(3)]],
    device const float* q_prev [[buffer(4)]],
    device float* w [[buffer(5)]],
    device const float* beta_prev [[buffer(6)]],
    constant uint& n [[buffer(7)]],
    constant uint& has_prev [[buffer(8)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float y = 0.0f;
    for (uint k = start; k < end; ++k) {
        y += values[k] * q_curr[col_indices[k]];
    }
    if (has_prev != 0) {
        y -= beta_prev[0] * q_prev[row];
    }
    w[row] = y;
}

kernel void slq_reduce_alpha(
    device const float* partialSums [[buffer(0)]],
    device float* alphaOut [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float shared[32];
    float sum = 0.0f;
    for (uint i = tid; i < num_tgs; i += tg_size) {
        sum += partialSums[i];
    }
    float total = tg_reduce_sum_f1(
        sum, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        alphaOut[0] = total;
    }
}

kernel void slq_axpy_norm2(
    device const float* q_curr [[buffer(0)]],
    device float* w [[buffer(1)]],
    device const float* alpha [[buffer(2)]],
    device float* partialSums [[buffer(3)]],
    constant uint& n [[buffer(4)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float shared[32];
    float val2 = 0.0f;
    if (gid < n) {
        float wi = w[gid] - alpha[0] * q_curr[gid];
        w[gid] = wi;
        val2 = wi * wi;
    }
    float total = tg_reduce_sum_f1(
        val2, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        partialSums[tg_id] = total;
    }
}

kernel void slq_reduce_beta_inv(
    device const float* partialSums [[buffer(0)]],
    device float* betaOut [[buffer(1)]],
    device float* invBetaOut [[buffer(2)]],
    constant uint& num_tgs [[buffer(3)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float shared[32];
    float sum = 0.0f;
    for (uint i = tid; i < num_tgs; i += tg_size) {
        sum += partialSums[i];
    }
    float total = tg_reduce_sum_f1(
        sum, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        float b = sqrt(max(total, 0.0f));
        betaOut[0] = b;
        invBetaOut[0] = (b > 1e-6f) ? (1.0f / b) : 0.0f;
    }
}

kernel void slq_scale_next(
    device const float* w [[buffer(0)]],
    device float* q_next [[buffer(1)]],
    device const float* invBeta [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    q_next[row] = w[row] * invBeta[0];
}

// MARK: - Batched SLQ (Lanczos) Kernels (B=4)

kernel void slq_spmm_sub_b4(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float4* q_curr [[buffer(3)]],
    device const float4* q_prev [[buffer(4)]],
    device float4* w [[buffer(5)]],
    device const float4* beta_prev [[buffer(6)]],
    constant uint& n [[buffer(7)]],
    constant uint& has_prev [[buffer(8)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float4 y = float4(0.0f);
    for (uint k = start; k < end; ++k) {
        y += values[k] * q_curr[col_indices[k]];
    }
    if (has_prev != 0) {
        y -= beta_prev[0] * q_prev[row];
    }
    w[row] = y;
}

kernel void slq_reduce_alpha_b4(
    device const float4* partialSums [[buffer(0)]],
    device float4* alphaOut [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float4 shared[32];
    float4 sum = float4(0.0f);
    for (uint i = tid; i < num_tgs; i += tg_size) {
        sum += partialSums[i];
    }
    float4 total = tg_reduce_sum_f4(
        sum, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        alphaOut[0] = total;
    }
}

kernel void slq_axpy_norm2_b4(
    device const float4* q_curr [[buffer(0)]],
    device float4* w [[buffer(1)]],
    device const float4* alpha [[buffer(2)]],
    device float4* partialSums [[buffer(3)]],
    constant uint& n [[buffer(4)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float4 shared[32];
    float4 val2 = float4(0.0f);
    if (gid < n) {
        float4 wi = w[gid] - alpha[0] * q_curr[gid];
        w[gid] = wi;
        val2 = wi * wi;
    }
    float4 total = tg_reduce_sum_f4(
        val2, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        partialSums[tg_id] = total;
    }
}

kernel void slq_reduce_beta_inv_b4(
    device const float4* partialSums [[buffer(0)]],
    device float4* betaOut [[buffer(1)]],
    device float4* invBetaOut [[buffer(2)]],
    constant uint& num_tgs [[buffer(3)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float4 shared[32];
    float4 sum = float4(0.0f);
    for (uint i = tid; i < num_tgs; i += tg_size) {
        sum += partialSums[i];
    }
    float4 total = tg_reduce_sum_f4(
        sum, shared, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        float4 b = sqrt(max(total, float4(0.0f)));
        betaOut[0] = b;
        invBetaOut[0] = select(float4(0.0f), 1.0f / b, b > float4(1e-6f));
    }
}

kernel void slq_scale_next_b4(
    device const float4* w [[buffer(0)]],
    device float4* q_next [[buffer(1)]],
    device const float4* invBeta [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    q_next[row] = w[row] * invBeta[0];
}

// MARK: - Batched SLQ (Lanczos) Kernels (B=8)

kernel void slq_spmm_sub_b8(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const Float8* q_curr [[buffer(3)]],
    device const Float8* q_prev [[buffer(4)]],
    device Float8* w [[buffer(5)]],
    device const Float8* beta_prev [[buffer(6)]],
    constant uint& n [[buffer(7)]],
    constant uint& has_prev [[buffer(8)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float4 y_lo = float4(0.0f);
    float4 y_hi = float4(0.0f);
    for (uint k = start; k < end; ++k) {
        float val = values[k];
        Float8 q = q_curr[col_indices[k]];
        y_lo += val * q.lo;
        y_hi += val * q.hi;
    }
    if (has_prev != 0) {
        Float8 bp = beta_prev[0];
        Float8 qp = q_prev[row];
        y_lo -= bp.lo * qp.lo;
        y_hi -= bp.hi * qp.hi;
    }
    Float8 res;
    res.lo = y_lo;
    res.hi = y_hi;
    w[row] = res;
}

kernel void slq_reduce_alpha_b8(
    device const Float8* partialSums [[buffer(0)]],
    device Float8* alphaOut [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float4 sharedLo[32];
    threadgroup float4 sharedHi[32];
    float4 sumLo = float4(0.0f);
    float4 sumHi = float4(0.0f);
    for (uint i = tid; i < num_tgs; i += tg_size) {
        Float8 p = partialSums[i];
        sumLo += p.lo;
        sumHi += p.hi;
    }
    float4 totalLo = tg_reduce_sum_f4(
        sumLo, sharedLo, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    float4 totalHi = tg_reduce_sum_f4(
        sumHi, sharedHi, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        Float8 out;
        out.lo = totalLo;
        out.hi = totalHi;
        alphaOut[0] = out;
    }
}

kernel void slq_axpy_norm2_b8(
    device const Float8* q_curr [[buffer(0)]],
    device Float8* w [[buffer(1)]],
    device const Float8* alpha [[buffer(2)]],
    device Float8* partialSums [[buffer(3)]],
    constant uint& n [[buffer(4)]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float4 sharedLo[32];
    threadgroup float4 sharedHi[32];
    float4 val2Lo = float4(0.0f);
    float4 val2Hi = float4(0.0f);
    if (gid < n) {
        Float8 a = alpha[0];
        Float8 q = q_curr[gid];
        Float8 wi = w[gid];
        wi.lo -= a.lo * q.lo;
        wi.hi -= a.hi * q.hi;
        w[gid] = wi;
        val2Lo = wi.lo * wi.lo;
        val2Hi = wi.hi * wi.hi;
    }
    float4 totalLo = tg_reduce_sum_f4(
        val2Lo, sharedLo, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    float4 totalHi = tg_reduce_sum_f4(
        val2Hi, sharedHi, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        Float8 out;
        out.lo = totalLo;
        out.hi = totalHi;
        partialSums[tg_id] = out;
    }
}

kernel void slq_reduce_beta_inv_b8(
    device const Float8* partialSums [[buffer(0)]],
    device Float8* betaOut [[buffer(1)]],
    device Float8* invBetaOut [[buffer(2)]],
    constant uint& num_tgs [[buffer(3)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]],
    uint simd_lane_id [[thread_index_in_simdgroup]],
    uint simd_group_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]],
    uint simd_width [[threads_per_simdgroup]])
{
    threadgroup float4 sharedLo[32];
    threadgroup float4 sharedHi[32];
    float4 sumLo = float4(0.0f);
    float4 sumHi = float4(0.0f);
    for (uint i = tid; i < num_tgs; i += tg_size) {
        Float8 p = partialSums[i];
        sumLo += p.lo;
        sumHi += p.hi;
    }
    float4 totalLo = tg_reduce_sum_f4(
        sumLo, sharedLo, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    float4 totalHi = tg_reduce_sum_f4(
        sumHi, sharedHi, simd_lane_id, simd_group_id, num_simd_groups, simd_width);
    if (simd_group_id == 0 && simd_lane_id == 0) {
        Float8 b;
        b.lo = sqrt(max(totalLo, float4(0.0f)));
        b.hi = sqrt(max(totalHi, float4(0.0f)));
        betaOut[0] = b;
        Float8 ib;
        ib.lo = select(float4(0.0f), 1.0f / b.lo, b.lo > float4(1e-6f));
        ib.hi = select(float4(0.0f), 1.0f / b.hi, b.hi > float4(1e-6f));
        invBetaOut[0] = ib;
    }
}

kernel void slq_scale_next_b8(
    device const Float8* w [[buffer(0)]],
    device Float8* q_next [[buffer(1)]],
    device const Float8* invBeta [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= n) return;
    Float8 wi = w[row];
    Float8 ib = invBeta[0];
    Float8 res;
    res.lo = wi.lo * ib.lo;
    res.hi = wi.hi * ib.hi;
    q_next[row] = res;
}
)";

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

  id<MTLComputePipelineState> getKpmFirstPipe() const { return pipeKpmFirst; }
  id<MTLComputePipelineState> getKpmRecPipe() const { return pipeKpmRec; }
  id<MTLComputePipelineState> getKpmDotPipe() const { return pipeKpmDot; }
  id<MTLComputePipelineState> getKpmDotPairPipe() const
  {
    return pipeKpmDotPair;
  }

  id<MTLComputePipelineState> getKpmFirstB4Pipe() const
  {
    return pipeKpmFirstB4;
  }
  id<MTLComputePipelineState> getKpmRecB4Pipe() const { return pipeKpmRecB4; }
  id<MTLComputePipelineState> getKpmDotB4Pipe() const { return pipeKpmDotB4; }
  id<MTLComputePipelineState> getKpmDotPairB4Pipe() const
  {
    return pipeKpmDotPairB4;
  }

  id<MTLComputePipelineState> getKpmFirstB8Pipe() const
  {
    return pipeKpmFirstB8;
  }
  id<MTLComputePipelineState> getKpmRecB8Pipe() const { return pipeKpmRecB8; }
  id<MTLComputePipelineState> getKpmDotB8Pipe() const { return pipeKpmDotB8; }
  id<MTLComputePipelineState> getKpmDotPairB8Pipe() const
  {
    return pipeKpmDotPairB8;
  }

  id<MTLComputePipelineState> getSlqSpmmSubPipe() const
  {
    return pipeSlqSpmmSub;
  }
  id<MTLComputePipelineState> getSlqReduceAlphaPipe() const
  {
    return pipeSlqReduceAlpha;
  }
  id<MTLComputePipelineState> getSlqAxpyNorm2Pipe() const
  {
    return pipeSlqAxpyNorm2;
  }
  id<MTLComputePipelineState> getSlqReduceBetaInvPipe() const
  {
    return pipeSlqReduceBetaInv;
  }
  id<MTLComputePipelineState> getSlqScaleNextPipe() const
  {
    return pipeSlqScaleNext;
  }

  id<MTLComputePipelineState> getSlqSpmmSubB4Pipe() const
  {
    return pipeSlqSpmmSubB4;
  }
  id<MTLComputePipelineState> getSlqReduceAlphaB4Pipe() const
  {
    return pipeSlqReduceAlphaB4;
  }
  id<MTLComputePipelineState> getSlqAxpyNorm2B4Pipe() const
  {
    return pipeSlqAxpyNorm2B4;
  }
  id<MTLComputePipelineState> getSlqReduceBetaInvB4Pipe() const
  {
    return pipeSlqReduceBetaInvB4;
  }
  id<MTLComputePipelineState> getSlqScaleNextB4Pipe() const
  {
    return pipeSlqScaleNextB4;
  }

  id<MTLComputePipelineState> getSlqSpmmSubB8Pipe() const
  {
    return pipeSlqSpmmSubB8;
  }
  id<MTLComputePipelineState> getSlqReduceAlphaB8Pipe() const
  {
    return pipeSlqReduceAlphaB8;
  }
  id<MTLComputePipelineState> getSlqAxpyNorm2B8Pipe() const
  {
    return pipeSlqAxpyNorm2B8;
  }
  id<MTLComputePipelineState> getSlqReduceBetaInvB8Pipe() const
  {
    return pipeSlqReduceBetaInvB8;
  }
  id<MTLComputePipelineState> getSlqScaleNextB8Pipe() const
  {
    return pipeSlqScaleNextB8;
  }

private:
  bool available = false;
  id<MTLDevice> device = nil;
  id<MTLCommandQueue> queue = nil;

  id<MTLComputePipelineState> pipeKpmFirst = nil;
  id<MTLComputePipelineState> pipeKpmRec = nil;
  id<MTLComputePipelineState> pipeKpmDot = nil;
  id<MTLComputePipelineState> pipeKpmDotPair = nil;

  id<MTLComputePipelineState> pipeKpmFirstB4 = nil;
  id<MTLComputePipelineState> pipeKpmRecB4 = nil;
  id<MTLComputePipelineState> pipeKpmDotB4 = nil;
  id<MTLComputePipelineState> pipeKpmDotPairB4 = nil;

  id<MTLComputePipelineState> pipeKpmFirstB8 = nil;
  id<MTLComputePipelineState> pipeKpmRecB8 = nil;
  id<MTLComputePipelineState> pipeKpmDotB8 = nil;
  id<MTLComputePipelineState> pipeKpmDotPairB8 = nil;

  id<MTLComputePipelineState> pipeSlqSpmmSub = nil;
  id<MTLComputePipelineState> pipeSlqReduceAlpha = nil;
  id<MTLComputePipelineState> pipeSlqAxpyNorm2 = nil;
  id<MTLComputePipelineState> pipeSlqReduceBetaInv = nil;
  id<MTLComputePipelineState> pipeSlqScaleNext = nil;

  id<MTLComputePipelineState> pipeSlqSpmmSubB4 = nil;
  id<MTLComputePipelineState> pipeSlqReduceAlphaB4 = nil;
  id<MTLComputePipelineState> pipeSlqAxpyNorm2B4 = nil;
  id<MTLComputePipelineState> pipeSlqReduceBetaInvB4 = nil;
  id<MTLComputePipelineState> pipeSlqScaleNextB4 = nil;

  id<MTLComputePipelineState> pipeSlqSpmmSubB8 = nil;
  id<MTLComputePipelineState> pipeSlqReduceAlphaB8 = nil;
  id<MTLComputePipelineState> pipeSlqAxpyNorm2B8 = nil;
  id<MTLComputePipelineState> pipeSlqReduceBetaInvB8 = nil;
  id<MTLComputePipelineState> pipeSlqScaleNextB8 = nil;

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

  MetalBackend()
  {
    @autoreleasepool {
      device = MTLCreateSystemDefaultDevice();
      if (!device) {
        return;
      }

      queue = [device newCommandQueue];
      if (!queue) {
        return;
      }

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

      pipeKpmFirst = makePipe(device, library, @"kpm_step_first");
      pipeKpmRec = makePipe(device, library, @"kpm_step_recurrence");
      pipeKpmDot = makePipe(device, library, @"kpm_dot");
      pipeKpmDotPair = makePipe(device, library, @"kpm_dot_pair");

      pipeKpmFirstB4 = makePipe(device, library, @"kpm_step_first_b4");
      pipeKpmRecB4 = makePipe(device, library, @"kpm_step_recurrence_b4");
      pipeKpmDotB4 = makePipe(device, library, @"kpm_dot_b4");
      pipeKpmDotPairB4 = makePipe(device, library, @"kpm_dot_pair_b4");

      pipeKpmFirstB8 = makePipe(device, library, @"kpm_step_first_b8");
      pipeKpmRecB8 = makePipe(device, library, @"kpm_step_recurrence_b8");
      pipeKpmDotB8 = makePipe(device, library, @"kpm_dot_b8");
      pipeKpmDotPairB8 = makePipe(device, library, @"kpm_dot_pair_b8");

      pipeSlqSpmmSub = makePipe(device, library, @"slq_spmm_sub");
      pipeSlqReduceAlpha = makePipe(device, library, @"slq_reduce_alpha");
      pipeSlqAxpyNorm2 = makePipe(device, library, @"slq_axpy_norm2");
      pipeSlqReduceBetaInv = makePipe(device, library, @"slq_reduce_beta_inv");
      pipeSlqScaleNext = makePipe(device, library, @"slq_scale_next");

      pipeSlqSpmmSubB4 = makePipe(device, library, @"slq_spmm_sub_b4");
      pipeSlqReduceAlphaB4 = makePipe(device, library, @"slq_reduce_alpha_b4");
      pipeSlqAxpyNorm2B4 = makePipe(device, library, @"slq_axpy_norm2_b4");
      pipeSlqReduceBetaInvB4 =
        makePipe(device, library, @"slq_reduce_beta_inv_b4");
      pipeSlqScaleNextB4 = makePipe(device, library, @"slq_scale_next_b4");

      pipeSlqSpmmSubB8 = makePipe(device, library, @"slq_spmm_sub_b8");
      pipeSlqReduceAlphaB8 = makePipe(device, library, @"slq_reduce_alpha_b8");
      pipeSlqAxpyNorm2B8 = makePipe(device, library, @"slq_axpy_norm2_b8");
      pipeSlqReduceBetaInvB8 =
        makePipe(device, library, @"slq_reduce_beta_inv_b8");
      pipeSlqScaleNextB8 = makePipe(device, library, @"slq_scale_next_b8");

      if (pipeKpmFirst && pipeKpmRec && pipeKpmDot && pipeKpmDotPair &&
          pipeSlqSpmmSub && pipeSlqReduceAlpha && pipeSlqAxpyNorm2 &&
          pipeSlqReduceBetaInv && pipeSlqScaleNext) {
        available = true;
      }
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
                      id<MTLComputePipelineState> pFirst,
                      id<MTLComputePipelineState> pRec,
                      id<MTLComputePipelineState> pDot,
                      id<MTLComputePipelineState> pDotPair,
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
                      const size_t numMoments,
                      const size_t laneCount)
  {
    const NSUInteger slotStride =
      static_cast<NSUInteger>(numTgs) * laneCount * sizeof(float);

    if (numMoments == 1) {
      [enc setComputePipelineState:pDot];
      [enc setBuffer:bufU[0] offset:0 atIndex:0];
      [enc setBuffer:bufU[0] offset:0 atIndex:1];
      [enc setBuffer:bufPartials offset:0 atIndex:2];
      [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:3];
      [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];
      return;
    }

    // u1 = (A * u0 - c * u0) / w
    [enc setComputePipelineState:pFirst];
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
    [enc setComputePipelineState:pDotPair];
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
        [enc setComputePipelineState:pRec];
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

        [enc setComputePipelineState:pDotPair];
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
        [enc setComputePipelineState:pDot];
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

    id<MTLComputePipelineState> pStepFirst = backend.getKpmFirstPipe();
    id<MTLComputePipelineState> pStepRec = backend.getKpmRecPipe();
    id<MTLComputePipelineState> pDot = backend.getKpmDotPipe();
    id<MTLComputePipelineState> pDotPair = backend.getKpmDotPairPipe();

    id<MTLComputePipelineState> pStepFirstB4 = backend.getKpmFirstB4Pipe();
    id<MTLComputePipelineState> pStepRecB4 = backend.getKpmRecB4Pipe();
    id<MTLComputePipelineState> pDotB4 = backend.getKpmDotB4Pipe();
    id<MTLComputePipelineState> pDotPairB4 = backend.getKpmDotPairB4Pipe();

    id<MTLComputePipelineState> pStepFirstB8 = backend.getKpmFirstB8Pipe();
    id<MTLComputePipelineState> pStepRecB8 = backend.getKpmRecB8Pipe();
    id<MTLComputePipelineState> pDotB8 = backend.getKpmDotB8Pipe();
    id<MTLComputePipelineState> pDotPairB8 = backend.getKpmDotPairB8Pipe();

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

    id<MTLBuffer> bufU[3] = { nil, nil, nil };
    id<MTLBuffer> bufPartials = nil;

    id<MTLBuffer> bufUB4[3] = { nil, nil, nil };
    id<MTLBuffer> bufPartialsB4 = nil;

    id<MTLBuffer> bufUB8[3] = { nil, nil, nil };
    id<MTLBuffer> bufPartialsB8 = nil;

    if (batchSize >= 8 && pStepFirstB8 && pStepRecB8 && pDotB8 && pDotPairB8) {
      for (int k = 0; k < 3; ++k) {
        bufUB8[k] = [device newBufferWithLength:sizeof(float) * 8 * N
                                        options:MTLResourceStorageModeShared];
      }
      bufPartialsB8 =
        [device newBufferWithLength:sizeof(float) * 8 * numMoments * numTgs
                            options:MTLResourceStorageModeShared];
    }
    if (batchSize >= 4 && pStepFirstB4 && pStepRecB4 && pDotB4 && pDotPairB4) {
      for (int k = 0; k < 3; ++k) {
        bufUB4[k] = [device newBufferWithLength:sizeof(float) * 4 * N
                                        options:MTLResourceStorageModeShared];
      }
      bufPartialsB4 =
        [device newBufferWithLength:sizeof(float) * 4 * numMoments * numTgs
                            options:MTLResourceStorageModeShared];
    }
    for (int k = 0; k < 3; ++k) {
      bufU[k] = [device newBufferWithLength:sizeof(float) * N
                                    options:MTLResourceStorageModeShared];
    }
    bufPartials =
      [device newBufferWithLength:sizeof(float) * numMoments * numTgs
                          options:MTLResourceStorageModeShared];

    const Eigen::Index numMomentsIdx = static_cast<Eigen::Index>(numMoments);
    Eigen::VectorXd avgMoments = Eigen::VectorXd::Zero(numMomentsIdx);

    std::mt19937_64 rng(42);
    std::uniform_int_distribution<int> coin(0, 1);
    const double scale = 1.0 / std::sqrt(static_cast<double>(n));

    size_t vectorsProcessed = 0;
    while (vectorsProcessed < numRandomVectors) {
      const size_t rem = numRandomVectors - vectorsProcessed;

      if (batchSize >= 8 && rem >= 8 && pStepFirstB8 && pStepRecB8 && pDotB8 &&
          pDotPairB8) {
        std::vector<float> vB8(8 * N);
        for (uint32_t b = 0; b < 8; ++b) {
          for (uint32_t i = 0; i < N; ++i) {
            vB8[8 * i + b] = static_cast<float>(coin(rng) ? scale : -scale);
          }
        }
        std::memcpy([bufUB8[0] contents], vB8.data(), sizeof(float) * 8 * N);

        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

        encodeKpmBatch(enc,
                       pStepFirstB8,
                       pStepRecB8,
                       pDotB8,
                       pDotPairB8,
                       bufRowPtr,
                       bufColIdx,
                       bufValues,
                       bufUB8,
                       bufPartialsB8,
                       cVal,
                       wVal,
                       nVal,
                       tgSize,
                       numTgs,
                       numMoments,
                       8);

        [enc endEncoding];
        [cmd commit];
        [cmd waitUntilCompleted];

        const float* parts =
          static_cast<const float*>([bufPartialsB8 contents]);
        accumulateBatchMoments(parts, numTgs, numMoments, 8, avgMoments);
        vectorsProcessed += 8;

      } else if (batchSize >= 4 && rem >= 4 && pStepFirstB4 && pStepRecB4 &&
                 pDotB4 && pDotPairB4) {
        std::vector<float> vB4(4 * N);
        for (uint32_t b = 0; b < 4; ++b) {
          for (uint32_t i = 0; i < N; ++i) {
            vB4[4 * i + b] = static_cast<float>(coin(rng) ? scale : -scale);
          }
        }
        std::memcpy([bufUB4[0] contents], vB4.data(), sizeof(float) * 4 * N);

        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

        encodeKpmBatch(enc,
                       pStepFirstB4,
                       pStepRecB4,
                       pDotB4,
                       pDotPairB4,
                       bufRowPtr,
                       bufColIdx,
                       bufValues,
                       bufUB4,
                       bufPartialsB4,
                       cVal,
                       wVal,
                       nVal,
                       tgSize,
                       numTgs,
                       numMoments,
                       4);

        [enc endEncoding];
        [cmd commit];
        [cmd waitUntilCompleted];

        const float* parts =
          static_cast<const float*>([bufPartialsB4 contents]);
        accumulateBatchMoments(parts, numTgs, numMoments, 4, avgMoments);
        vectorsProcessed += 4;

      } else {
        std::vector<float> vFloat(N);
        for (uint32_t i = 0; i < N; ++i) {
          vFloat[i] = static_cast<float>(coin(rng) ? scale : -scale);
        }
        std::memcpy([bufU[0] contents], vFloat.data(), sizeof(float) * N);

        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

        encodeKpmBatch(enc,
                       pStepFirst,
                       pStepRec,
                       pDot,
                       pDotPair,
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
                       numMoments,
                       1);

        [enc endEncoding];
        [cmd commit];
        [cmd waitUntilCompleted];

        const float* parts = static_cast<const float*>([bufPartials contents]);
        accumulateBatchMoments(parts, numTgs, numMoments, 1, avgMoments);
        vectorsProcessed += 1;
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

    id<MTLComputePipelineState> pDot = backend.getKpmDotPipe();
    id<MTLComputePipelineState> pDotB4 = backend.getKpmDotB4Pipe();
    id<MTLComputePipelineState> pDotB8 = backend.getKpmDotB8Pipe();

    id<MTLComputePipelineState> pSpmmSub = backend.getSlqSpmmSubPipe();
    id<MTLComputePipelineState> pRedAlpha = backend.getSlqReduceAlphaPipe();
    id<MTLComputePipelineState> pAxpyNorm2 = backend.getSlqAxpyNorm2Pipe();
    id<MTLComputePipelineState> pRedBetaInv = backend.getSlqReduceBetaInvPipe();
    id<MTLComputePipelineState> pScaleNext = backend.getSlqScaleNextPipe();

    id<MTLComputePipelineState> pSpmmSubB4 = backend.getSlqSpmmSubB4Pipe();
    id<MTLComputePipelineState> pRedAlphaB4 = backend.getSlqReduceAlphaB4Pipe();
    id<MTLComputePipelineState> pAxpyNorm2B4 = backend.getSlqAxpyNorm2B4Pipe();
    id<MTLComputePipelineState> pRedBetaInvB4 =
      backend.getSlqReduceBetaInvB4Pipe();
    id<MTLComputePipelineState> pScaleNextB4 = backend.getSlqScaleNextB4Pipe();

    id<MTLComputePipelineState> pSpmmSubB8 = backend.getSlqSpmmSubB8Pipe();
    id<MTLComputePipelineState> pRedAlphaB8 = backend.getSlqReduceAlphaB8Pipe();
    id<MTLComputePipelineState> pAxpyNorm2B8 = backend.getSlqAxpyNorm2B8Pipe();
    id<MTLComputePipelineState> pRedBetaInvB8 =
      backend.getSlqReduceBetaInvB8Pipe();
    id<MTLComputePipelineState> pScaleNextB8 = backend.getSlqScaleNextB8Pipe();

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

    auto runLanczosBatch = [&](id<MTLComputePipelineState> pSub,
                               id<MTLComputePipelineState> pDotFn,
                               id<MTLComputePipelineState> pRAlpha,
                               id<MTLComputePipelineState> pANorm2,
                               id<MTLComputePipelineState> pRBeta,
                               id<MTLComputePipelineState> pScale,
                               const size_t startActiveIdx,
                               const size_t laneCount) {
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

        [enc setComputePipelineState:pSub];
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

        [enc setComputePipelineState:pDotFn];
        [enc setBuffer:qCurr offset:0 atIndex:0];
        [enc setBuffer:bufW offset:0 atIndex:1];
        [enc setBuffer:bufPartials offset:0 atIndex:2];
        [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:3];
        [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];

        [enc setComputePipelineState:pRAlpha];
        [enc setBuffer:bufPartials offset:0 atIndex:0];
        [enc setBuffer:bufAlpha offset:currScalarOffset atIndex:1];
        [enc setBytes:&numTgsVal length:sizeof(uint32_t) atIndex:2];
        [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];

        [enc setComputePipelineState:pANorm2];
        [enc setBuffer:qCurr offset:0 atIndex:0];
        [enc setBuffer:bufW offset:0 atIndex:1];
        [enc setBuffer:bufAlpha offset:currScalarOffset atIndex:2];
        [enc setBuffer:bufPartials offset:0 atIndex:3];
        [enc setBytes:&nVal length:sizeof(uint32_t) atIndex:4];
        [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];

        if (step + 1 < maxSteps) {
          [enc setComputePipelineState:pRBeta];
          [enc setBuffer:bufPartials offset:0 atIndex:0];
          [enc setBuffer:bufBeta offset:currScalarOffset atIndex:1];
          [enc setBuffer:bufInvBeta offset:currScalarOffset atIndex:2];
          [enc setBytes:&numTgsVal length:sizeof(uint32_t) atIndex:3];
          [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];

          [enc setComputePipelineState:pScale];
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
    while (processed < totalActive) {
      const size_t rem = totalActive - processed;
      if (rem >= 8 && pSpmmSubB8 && pDotB8 && pRedAlphaB8 && pAxpyNorm2B8 &&
          pRedBetaInvB8 && pScaleNextB8) {
        runLanczosBatch(pSpmmSubB8,
                        pDotB8,
                        pRedAlphaB8,
                        pAxpyNorm2B8,
                        pRedBetaInvB8,
                        pScaleNextB8,
                        processed,
                        8);
        processed += 8;
      } else if (rem >= 4 && pSpmmSubB4 && pDotB4 && pRedAlphaB4 &&
                 pAxpyNorm2B4 && pRedBetaInvB4 && pScaleNextB4) {
        runLanczosBatch(pSpmmSubB4,
                        pDotB4,
                        pRedAlphaB4,
                        pAxpyNorm2B4,
                        pRedBetaInvB4,
                        pScaleNextB4,
                        processed,
                        4);
        processed += 4;
      } else {
        runLanczosBatch(pSpmmSub,
                        pDot,
                        pRedAlpha,
                        pAxpyNorm2,
                        pRedBetaInv,
                        pScaleNext,
                        processed,
                        1);
        processed += 1;
      }
    }
  }
}

} // namespace pylimer_tools::calc
