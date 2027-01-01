#ifndef METAL_FORCE_BALANCE_SHADERS_H
#define METAL_FORCE_BALANCE_SHADERS_H

namespace pylimer_tools::sim::mehp::detail {

inline constexpr const char* metalForceBalanceShaders = R"(
#include <metal_stdlib>
using namespace metal;

struct CGState {
    float rho;
    float alpha;
    float beta;
    float initial_rho;
    float tolSq;
    uint converged;
    uint iter;
    uint maxIters;
};

struct CGState3D {
    float4 rho;
    float4 initial_rho;
    float4 alpha;
    float4 beta;
    uint4 activeMask;
    uint iter;
    uint maxIters;
    uint converged;
    float tolSq;
};

// ============================================================================
// 2-Level SIMDgroup Reduction Helpers (1 threadgroup barrier instead of 8)
// ============================================================================

inline float tg_reduce_sum_f(float val,
                             threadgroup float* simdSums,
                             uint simd_lane,
                             uint simd_id,
                             uint num_simds)
{
    val = simd_sum(val);
    if (simd_lane == 0) {
        simdSums[simd_id] = val;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    float total = 0.0f;
    if (simd_id == 0) {
        float v = (simd_lane < num_simds) ? simdSums[simd_lane] : 0.0f;
        total = simd_sum(v);
    }
    return total;
}

inline float3 tg_reduce_sum_f3(float3 val,
                               threadgroup float4* simdSums,
                               uint simd_lane,
                               uint simd_id,
                               uint num_simds)
{
    float3 s = float3(simd_sum(val.x), simd_sum(val.y), simd_sum(val.z));
    if (simd_lane == 0) {
        simdSums[simd_id] = float4(s, 0.0f);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    float3 total = float3(0.0f);
    if (simd_id == 0) {
        float3 v = (simd_lane < num_simds) ? simdSums[simd_lane].xyz : float3(0.0f);
        total = float3(simd_sum(v.x), simd_sum(v.y), simd_sum(v.z));
    }
    return total;
}

inline float3 simd_shuffle_down_float3(float3 v, ushort delta) {
    return float3(
        simd_shuffle_down(v.x, delta),
        simd_shuffle_down(v.y, delta),
        simd_shuffle_down(v.z, delta)
    );
}

// ============================================================================
// 1D SpMV Kernels
// ============================================================================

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
    if (state->converged != 0) return;
    uint row = gid / 8;
    uint lane = simd_lane % 8;
    if (row >= numRows) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float sum = 0.0f;
    for (uint k = start + lane; k < end; k += 8) {
        sum = fma(values[k], x[col_indices[k]], sum);
    }
    sum += simd_shuffle_down(sum, 4);
    sum += simd_shuffle_down(sum, 2);
    sum += simd_shuffle_down(sum, 1);
    if (lane == 0) {
        y[row] = sum;
    }
}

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
        sum = fma(values[k], x[col_indices[k]], sum);
    }
    sum += simd_shuffle_down(sum, 4);
    sum += simd_shuffle_down(sum, 2);
    sum += simd_shuffle_down(sum, 1);
    if (lane == 0) {
        y[row] = sum;
    }
}

// ============================================================================
// 16-Byte Aligned float4 3D Block-SpMM Kernels (Stateless & Fused Dot)
// ============================================================================

kernel void csr_spmm_3rhs_1t_stateless_f4(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float4* x [[buffer(3)]],
    device float4* y [[buffer(4)]],
    constant uint& numNodes [[buffer(5)]],
    uint row [[thread_position_in_grid]])
{
    if (row >= numNodes) return;
    uint start = row_ptrs[row];
    uint end = row_ptrs[row + 1];
    float3 sum = float3(0.0f);
    for (uint k = start; k < end; ++k) {
        sum = fma(values[k], x[col_indices[k]].xyz, sum);
    }
    y[row] = float4(sum, 0.0f);
}

kernel void csr_spmm_3rhs_coop2_stateless_f4(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float4* x [[buffer(3)]],
    device float4* y [[buffer(4)]],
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
        sum = fma(values[k], x[col_indices[k]].xyz, sum);
    }
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = float4(sum, 0.0f);
    }
}

kernel void csr_spmm_3rhs_coop4_stateless_f4(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float4* x [[buffer(3)]],
    device float4* y [[buffer(4)]],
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
        sum = fma(values[k], x[col_indices[k]].xyz, sum);
    }
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = float4(sum, 0.0f);
    }
}

kernel void csr_spmm_3rhs_coop8_stateless_f4(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float4* x [[buffer(3)]],
    device float4* y [[buffer(4)]],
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
        sum = fma(values[k], x[col_indices[k]].xyz, sum);
    }
    sum += simd_shuffle_down_float3(sum, 4);
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = float4(sum, 0.0f);
    }
}

// Hybrid degree-aware stateless float4 kernels
kernel void csr_spmm_3rhs_hybrid_low_coop2_stateless_f4(
    device const uint* row_indices [[buffer(0)]],
    device const uint* row_ptrs [[buffer(1)]],
    device const uint* col_indices [[buffer(2)]],
    device const float* values [[buffer(3)]],
    device const float4* x [[buffer(4)]],
    device float4* y [[buffer(5)]],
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
        sum = fma(values[k], x[col_indices[k]].xyz, sum);
    }
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = float4(sum, 0.0f);
    }
}

kernel void csr_spmm_3rhs_hybrid_high_coop8_stateless_f4(
    device const uint* row_indices [[buffer(0)]],
    device const uint* row_ptrs [[buffer(1)]],
    device const uint* col_indices [[buffer(2)]],
    device const float* values [[buffer(3)]],
    device const float4* x [[buffer(4)]],
    device float4* y [[buffer(5)]],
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
        sum = fma(values[k], x[col_indices[k]].xyz, sum);
    }
    sum += simd_shuffle_down_float3(sum, 4);
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = float4(sum, 0.0f);
    }
}

kernel void csr_spmm_3rhs_hybrid_high_coop16_stateless_f4(
    device const uint* row_indices [[buffer(0)]],
    device const uint* row_ptrs [[buffer(1)]],
    device const uint* col_indices [[buffer(2)]],
    device const float* values [[buffer(3)]],
    device const float4* x [[buffer(4)]],
    device float4* y [[buffer(5)]],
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
        sum = fma(values[k], x[col_indices[k]].xyz, sum);
    }
    sum += simd_shuffle_down_float3(sum, 8);
    sum += simd_shuffle_down_float3(sum, 4);
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (lane == 0) {
        y[row] = float4(sum, 0.0f);
    }
}

// ============================================================================
// Fused 3D PCG Kernels (float4 aligned, independent per-axis scalars, no bufZ)
// ============================================================================

// Kernel 1a: 1 thread per row SpMM + per-axis dot(p, Ap) (for avgNnz <= 8.0)
kernel void csr_spmm_3rhs_1t_dot_f4(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float4* p [[buffer(3)]],
    device float4* Ap [[buffer(4)]],
    device float4* partialSums [[buffer(5)]],
    device const CGState3D* state [[buffer(6)]],
    constant uint& numNodes [[buffer(7)]],
    threadgroup float4* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint row [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    if (state->converged != 0u) return;
    float3 dotVal = float3(0.0f);
    if (row < numNodes) {
        uint start = row_ptrs[row];
        uint end = row_ptrs[row + 1];
        float3 sum = float3(0.0f);
        for (uint k = start; k < end; ++k) {
            sum = fma(values[k], p[col_indices[k]].xyz, sum);
        }
        Ap[row] = float4(sum, 0.0f);
        dotVal = p[row].xyz * sum;
    }
    float3 total = tg_reduce_sum_f3(dotVal, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        partialSums[tg_id] = float4(total, 0.0f);
    }
}

// Kernel 1b: 4 threads per row cooperative SpMM + per-axis dot(p, Ap) (denser)
kernel void csr_spmm_3rhs_coop4_dot_f4(
    device const uint* row_ptrs [[buffer(0)]],
    device const uint* col_indices [[buffer(1)]],
    device const float* values [[buffer(2)]],
    device const float4* p [[buffer(3)]],
    device float4* Ap [[buffer(4)]],
    device float4* partialSums [[buffer(5)]],
    device const CGState3D* state [[buffer(6)]],
    constant uint& numNodes [[buffer(7)]],
    threadgroup float4* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    if (state->converged != 0u) return;
    uint row = gid / 4;
    uint lane = simd_lane % 4;
    float3 dotVal = float3(0.0f);
    float3 sum = float3(0.0f);
    if (row < numNodes) {
        uint start = row_ptrs[row];
        uint end = row_ptrs[row + 1];
        for (uint k = start + lane; k < end; k += 4) {
            sum = fma(values[k], p[col_indices[k]].xyz, sum);
        }
    }
    sum += simd_shuffle_down_float3(sum, 2);
    sum += simd_shuffle_down_float3(sum, 1);
    if (row < numNodes && lane == 0) {
        Ap[row] = float4(sum, 0.0f);
        dotVal = p[row].xyz * sum;
    }
    float3 total = tg_reduce_sum_f3(dotVal, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        partialSums[tg_id] = float4(total, 0.0f);
    }
}

// Kernel 2: Compute independent per-axis alpha = rho / pAp
kernel void cg_compute_alpha_3d(
    device const float4* partialSums [[buffer(0)]],
    device CGState3D* state [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    threadgroup float4* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    if (state->converged != 0u) return;
    float3 sum = float3(0.0f);
    for (uint i = tid; i < num_tgs; i += 256) {
        sum += partialSums[i].xyz;
    }
    float3 pAp = tg_reduce_sum_f3(sum, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        uint3 active = state->activeMask.xyz;
        float3 rho = state->rho.xyz;
        float3 alpha = float3(0.0f);
        uint anyActive = 0u;
        for (uint c = 0; c < 3; ++c) {
            if (active[c] != 0u) {
                if (abs(pAp[c]) <= 1e-20f || !isfinite(pAp[c])) {
                    active[c] = 0u;
                    alpha[c] = 0.0f;
                } else {
                    alpha[c] = rho[c] / pAp[c];
                    anyActive = 1u;
                }
            }
        }
        state->alpha = float4(alpha, 0.0f);
        state->activeMask = uint4(active, 0u);
        if (anyActive == 0u) {
            state->converged = 1u;
        }
    }
}

// Kernel 3: Fused x += alpha * p, r -= alpha * Ap, z = invD * r, dot(r, z)
kernel void cg_update_xr_jacobi_dot_3d_f4(
    device float4* x [[buffer(0)]],
    device float4* r [[buffer(1)]],
    device const float4* p [[buffer(2)]],
    device const float4* Ap [[buffer(3)]],
    device const float* invDiag [[buffer(4)]],
    device float4* partialSums [[buffer(5)]],
    device const CGState3D* state [[buffer(6)]],
    constant uint& numNodes [[buffer(7)]],
    constant uint& useJacobi [[buffer(8)]],
    threadgroup float4* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    if (state->converged != 0u) return;
    float3 dotVal = float3(0.0f);
    if (gid < numNodes) {
        float3 alpha = state->alpha.xyz;
        float3 p_val = p[gid].xyz;
        float3 ap_val = Ap[gid].xyz;
        float3 x_new = fma(alpha, p_val, x[gid].xyz);
        float3 r_new = fma(-alpha, ap_val, r[gid].xyz);
        x[gid] = float4(x_new, 0.0f);
        r[gid] = float4(r_new, 0.0f);
        float invD = (useJacobi != 0u) ? invDiag[gid] : 1.0f;
        dotVal = r_new * (invD * r_new);
    }
    float3 total = tg_reduce_sum_f3(dotVal, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        partialSums[tg_id] = float4(total, 0.0f);
    }
}

// Kernel 4: Compute independent per-axis beta and check convergence
kernel void cg_compute_beta_3d(
    device const float4* partialSums [[buffer(0)]],
    device CGState3D* state [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    threadgroup float4* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    if (state->converged != 0u) return;
    float3 sum = float3(0.0f);
    for (uint i = tid; i < num_tgs; i += 256) {
        sum += partialSums[i].xyz;
    }
    float3 rho_new = tg_reduce_sum_f3(sum, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        state->iter++;
        uint3 active = state->activeMask.xyz;
        float3 initRho = state->initial_rho.xyz;
        float3 rho = state->rho.xyz;
        float3 beta = float3(0.0f);
        float tolSq = state->tolSq;
        uint anyActive = 0u;
        for (uint c = 0; c < 3; ++c) {
            if (active[c] != 0u) {
                if (!isfinite(rho_new[c]) ||
                    abs(rho_new[c]) <= abs(initRho[c]) * tolSq ||
                    rho[c] == 0.0f) {
                    active[c] = 0u;
                    beta[c] = 0.0f;
                } else {
                    beta[c] = rho_new[c] / rho[c];
                    rho[c] = rho_new[c];
                    anyActive = 1u;
                }
            }
        }
        state->beta = float4(beta, 0.0f);
        state->rho = float4(rho, 0.0f);
        state->activeMask = uint4(active, 0u);
        if (anyActive == 0u || state->iter >= state->maxIters) {
            state->converged = 1u;
        }
    }
}

// Kernel 5: Update p = invDiag * r + beta * p (eliminates bufZ for 3D)
kernel void pcg_update_p_3d_f4(
    device float4* p [[buffer(0)]],
    device const float4* r [[buffer(1)]],
    device const float* invDiag [[buffer(2)]],
    device const CGState3D* state [[buffer(3)]],
    constant uint& numNodes [[buffer(4)]],
    constant uint& useJacobi [[buffer(5)]],
    uint gid [[thread_position_in_grid]])
{
    if (state->converged != 0u || gid >= numNodes) return;
    float invD = (useJacobi != 0u) ? invDiag[gid] : 1.0f;
    float3 beta = state->beta.xyz;
    p[gid] = float4(fma(beta, p[gid].xyz, invD * r[gid].xyz), 0.0f);
}

// Setup Kernel 1 (3D): r = b - (hasInitialX ? Ap : 0), p = invD * r, dot(r, p)
kernel void cg_init_residual_p_dot_3d_f4(
    device float4* x [[buffer(0)]],
    device const float4* b [[buffer(1)]],
    device const float4* Ap [[buffer(2)]],
    device float4* r [[buffer(3)]],
    device float4* p [[buffer(4)]],
    device const float* invDiag [[buffer(5)]],
    device float4* partialSums [[buffer(6)]],
    constant uint& numNodes [[buffer(7)]],
    constant uint& useJacobi [[buffer(8)]],
    constant uint& hasInitialX [[buffer(9)]],
    threadgroup float4* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    float3 dotVal = float3(0.0f);
    if (gid < numNodes) {
        float3 r_val;
        if (hasInitialX != 0u) {
            r_val = b[gid].xyz - Ap[gid].xyz;
        } else {
            x[gid] = float4(0.0f);
            r_val = b[gid].xyz;
        }
        r[gid] = float4(r_val, 0.0f);
        float invD = (useJacobi != 0u) ? invDiag[gid] : 1.0f;
        float3 z_val = invD * r_val;
        p[gid] = float4(z_val, 0.0f);
        dotVal = r_val * z_val;
    }
    float3 total = tg_reduce_sum_f3(dotVal, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        partialSums[tg_id] = float4(total, 0.0f);
    }
}

// Setup Kernel 2 (3D): reduce initial rho and initialize CGState3D on GPU
kernel void cg_init_state_3d(
    device const float4* partialSums [[buffer(0)]],
    device CGState3D* state [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    constant uint& maxIters [[buffer(3)]],
    constant float& tolSq [[buffer(4)]],
    threadgroup float4* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    float3 sum = float3(0.0f);
    for (uint i = tid; i < num_tgs; i += 256) {
        sum += partialSums[i].xyz;
    }
    float3 initRho = tg_reduce_sum_f3(sum, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        state->rho = float4(initRho, 0.0f);
        state->initial_rho = float4(initRho, 0.0f);
        state->alpha = float4(0.0f);
        state->beta = float4(0.0f);
        uint3 active = uint3(0u);
        uint anyActive = 0u;
        for (uint c = 0; c < 3; ++c) {
            if (isfinite(initRho[c]) && abs(initRho[c]) > 1e-24f) {
                active[c] = 1u;
                anyActive = 1u;
            }
        }
        state->activeMask = uint4(active, 0u);
        state->iter = 0u;
        state->maxIters = maxIters;
        state->tolSq = tolSq;
        state->converged = (anyActive == 0u) ? 1u : 0u;
    }
}

// ============================================================================
// Jacobi Extraction & 1D CG Kernels (2-level simd_sum, fused setup)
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

kernel void cg_init_residual_p_dot_1d(
    device float* x [[buffer(0)]],
    device const float* b [[buffer(1)]],
    device const float* Ap [[buffer(2)]],
    device float* r [[buffer(3)]],
    device float* p [[buffer(4)]],
    device const float* invDiag [[buffer(5)]],
    device float* partialSums [[buffer(6)]],
    constant uint& n [[buffer(7)]],
    constant uint& useJacobi [[buffer(8)]],
    constant uint& hasInitialX [[buffer(9)]],
    threadgroup float* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    float dotVal = 0.0f;
    if (gid < n) {
        float r_val;
        if (hasInitialX != 0u) {
            r_val = b[gid] - Ap[gid];
        } else {
            x[gid] = 0.0f;
            r_val = b[gid];
        }
        r[gid] = r_val;
        float invD = (useJacobi != 0u) ? invDiag[gid] : 1.0f;
        float z_val = invD * r_val;
        p[gid] = z_val;
        dotVal = r_val * z_val;
    }
    float total = tg_reduce_sum_f(dotVal, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        partialSums[tg_id] = total;
    }
}

kernel void cg_init_state_1d(
    device const float* partialSums [[buffer(0)]],
    device CGState* state [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    constant uint& maxIters [[buffer(3)]],
    constant float& tolSq [[buffer(4)]],
    threadgroup float* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    float sum = 0.0f;
    for (uint i = tid; i < num_tgs; i += 256) {
        sum += partialSums[i];
    }
    float initRho = tg_reduce_sum_f(sum, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        state->rho = initRho;
        state->initial_rho = initRho;
        state->alpha = 0.0f;
        state->beta = 0.0f;
        state->tolSq = tolSq;
        state->iter = 0u;
        state->maxIters = maxIters;
        state->converged = (!isfinite(initRho) || abs(initRho) <= 1e-24f) ? 1u : 0u;
    }
}

kernel void pcg_apply_jacobi_and_dot_1d(
    device const float* invDiag [[buffer(0)]],
    device const float* r [[buffer(1)]],
    device float* z [[buffer(2)]],
    device float* partialSums [[buffer(3)]],
    device const CGState* state [[buffer(4)]],
    constant uint& n [[buffer(5)]],
    threadgroup float* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    if (state->converged != 0) return;
    float sumVal = 0.0f;
    if (gid < n) {
        float invD = invDiag[gid];
        float r_val = r[gid];
        float z_val = invD * r_val;
        z[gid] = z_val;
        sumVal = r_val * z_val;
    }
    float total = tg_reduce_sum_f(sumVal, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        partialSums[tg_id] = total;
    }
}

kernel void dot_product(
    device const float* a [[buffer(0)]],
    device const float* b [[buffer(1)]],
    device float* partialSums [[buffer(2)]],
    device const CGState* state [[buffer(3)]],
    constant uint& n [[buffer(4)]],
    threadgroup float* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    if (state->converged != 0) return;
    float val = (gid < n) ? a[gid] * b[gid] : 0.0f;
    float total = tg_reduce_sum_f(val, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        partialSums[tg_id] = total;
    }
}

kernel void cg_compute_alpha(
    device const float* partialSums [[buffer(0)]],
    device CGState* state [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    threadgroup float* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    if (state->converged != 0) return;
    float sum = 0.0f;
    for (uint i = tid; i < num_tgs; i += 256) {
        sum += partialSums[i];
    }
    float pAp = tg_reduce_sum_f(sum, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        if (abs(pAp) <= 1e-20f || !isfinite(pAp)) {
            state->converged = 1;
        } else {
            state->alpha = state->rho / pAp;
        }
    }
}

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
    x[id] = fma(alpha, p[id], x[id]);
    r[id] = fma(-alpha, Ap[id], r[id]);
}

kernel void cg_compute_beta(
    device const float* partialSums [[buffer(0)]],
    device CGState* state [[buffer(1)]],
    constant uint& num_tgs [[buffer(2)]],
    threadgroup float* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    if (state->converged != 0) return;
    float sum = 0.0f;
    for (uint i = tid; i < num_tgs; i += 256) {
        sum += partialSums[i];
    }
    float rho_new = tg_reduce_sum_f(sum, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        state->iter++;
        if (!isfinite(rho_new) ||
            abs(rho_new) <= abs(state->initial_rho) * state->tolSq ||
            state->rho == 0.0f ||
            state->iter >= state->maxIters) {
            state->converged = 1;
        } else {
            state->beta = rho_new / state->rho;
            state->rho = rho_new;
        }
    }
}

kernel void pcg_update_p_1d(
    device float* p [[buffer(0)]],
    device const float* z [[buffer(1)]],
    device const CGState* state [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint id [[thread_position_in_grid]])
{
    if (state->converged != 0 || id >= n) return;
    float beta = state->beta;
    p[id] = fma(beta, p[id], z[id]);
}

// ============================================================================
// Center-of-Mass (Zero-Mode) Projection (3D float4 & 1D, 2-level simd_sum)
// ============================================================================

kernel void com_reduce_3d_f4(
    device const float4* x [[buffer(0)]],
    device float4* partialCom [[buffer(1)]],
    constant uint& numNodes [[buffer(2)]],
    threadgroup float4* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    float3 val = (gid < numNodes) ? x[gid].xyz : float3(0.0f);
    float3 total = tg_reduce_sum_f3(val, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        partialCom[tg_id] = float4(total, 0.0f);
    }
}

kernel void com_finalize_3d_f4(
    device const float4* partialCom [[buffer(0)]],
    device float4* comResult [[buffer(1)]],
    constant uint& numPartialSums [[buffer(2)]],
    constant uint& numNodes [[buffer(3)]],
    threadgroup float4* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    float3 sum = float3(0.0f);
    for (uint i = tid; i < numPartialSums; i += tg_size) {
        sum += partialCom[i].xyz;
    }
    float3 total = tg_reduce_sum_f3(sum, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        comResult[0] = float4(total / float(numNodes), 0.0f);
    }
}

kernel void com_project_3d_f4(
    device float4* x [[buffer(0)]],
    device const float4* comResult [[buffer(1)]],
    constant uint& numNodes [[buffer(2)]],
    uint gid [[thread_position_in_grid]])
{
    if (gid >= numNodes) return;
    float3 shift = comResult[0].xyz;
    x[gid] = float4(x[gid].xyz - shift, 0.0f);
}

kernel void com_reduce_3d_packed(
    device const float* x [[buffer(0)]],
    device float4* partialCom [[buffer(1)]],
    constant uint& numNodes [[buffer(2)]],
    threadgroup float4* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    float3 val = (gid < numNodes)
        ? float3(x[3u * gid + 0u], x[3u * gid + 1u], x[3u * gid + 2u])
        : float3(0.0f);
    float3 total = tg_reduce_sum_f3(val, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        partialCom[tg_id] = float4(total, 0.0f);
    }
}

kernel void com_project_3d_packed(
    device float* x [[buffer(0)]],
    device const float4* comResult [[buffer(1)]],
    constant uint& numNodes [[buffer(2)]],
    uint gid [[thread_position_in_grid]])
{
    if (gid >= numNodes) return;
    float3 shift = comResult[0].xyz;
    uint base = 3u * gid;
    x[base + 0u] -= shift.x;
    x[base + 1u] -= shift.y;
    x[base + 2u] -= shift.z;
}

kernel void com_reduce_1d(
    device const float* x [[buffer(0)]],
    device float* partialCom [[buffer(1)]],
    constant uint& n [[buffer(2)]],
    threadgroup float* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint gid [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    float val = (gid < n) ? x[gid] : 0.0f;
    float total = tg_reduce_sum_f(val, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        partialCom[tg_id] = total;
    }
}

kernel void com_finalize_1d(
    device const float* partialCom [[buffer(0)]],
    device float* comResult [[buffer(1)]],
    constant uint& numPartialSums [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    threadgroup float* simdSums [[threadgroup(0)]],
    uint tid [[thread_index_in_threadgroup]],
    uint tg_size [[threads_per_threadgroup]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simds [[simdgroups_per_threadgroup]])
{
    float sum = 0.0f;
    for (uint i = tid; i < numPartialSums; i += tg_size) {
        sum += partialCom[i];
    }
    float total = tg_reduce_sum_f(sum, simdSums, simd_lane, simd_id, num_simds);
    if (tid == 0) {
        comResult[0] = total / float(n);
    }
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
// End-to-End GPU Relaxation (Spring Strain & Inactivity Evaluation, float4)
// ============================================================================

kernel void evaluate_springs_strain_and_inactivity_f4(
    device const float4* coords [[buffer(0)]],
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

    float3 posA = coords[idxA].xyz;
    float3 posB = coords[idxB].xyz;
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
        // Conservative margin so float32 rounding never causes false negatives.
        if (weightedLen > breakingThreshold * (1.0f - 1e-4f)) {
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

} // namespace pylimer_tools::sim::mehp::detail

#endif // METAL_FORCE_BALANCE_SHADERS_H
