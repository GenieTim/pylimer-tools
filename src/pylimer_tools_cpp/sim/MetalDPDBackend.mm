#include "MetalDPDBackend.h"
#include "../utils/MetalContext.h"
#include "../utils/PeriodicGridUtils.h"
#include "../utils/utilityMacros.h"

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <simd/simd.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <deque>
#include <iostream>
#include <string>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::sim::dpd {

namespace {

  constexpr uint32_t kThreadgroupSize = 256u;
  constexpr uint32_t kPairThreadgroupSize = 128u;
  constexpr uint32_t kScanElemsPerBlock = 1024u;
  constexpr size_t kMinGridCellCap = 2000000;
  // Bounds the memory use; the three-level prefix sum supports
  // kScanElemsPerBlock^3 - 1 cells.
  constexpr size_t kMaxGridCells = 512UL * 512UL * 512UL - 1UL;
  constexpr int kMaxStepsPerCommandBuffer = 64;
  constexpr size_t kMaxInFlightCommandBuffers = 3;

  struct MetalSimParams
  {
    simd_float3x3 H;
    simd_float3x3 Hinv;
    simd_float3x3 Hred;
    simd_float3x3 HredInv;
    simd_float3 origin;
    simd_float3 boxL;
    simd_float3 invBoxL;
    simd_uint3 nCells;
    simd_int3 halfSpan;
    simd_float4 voronoiVecs[13];
    float safeInscribedRadiusSq;
    uint32_t fullAxisMask;
    uint32_t numAtoms;
    uint32_t totalCells;
    float A;
    float gamma;
    float k;
    float dt;
    float halfDt;
    float lambdaDt;
    float cutoffSq;
    float invCutoff;
    uint32_t stepLo;
    uint32_t stepHi;
    uint32_t seed0;
    uint32_t seed1;
    uint32_t numSlipAtoms;
    float bondRestLength;
    uint32_t numPairTypes;
    uint32_t conservativeVirialOnly;
    float randScale;
    float randBias;
  };

  static_assert(sizeof(MetalSimParams) % 16 == 0,
                "MetalSimParams size must be a multiple of 16 bytes.");

  struct MetalDeformParams
  {
    simd_float3x3 F;
    simd_float3x3 newH;
    simd_float3x3 newHinv;
    simd_float3 oldOrigin;
    simd_float3 newOrigin;
    uint32_t count;
    uint32_t pad0;
    uint32_t pad1;
    uint32_t pad2;
  };

  static_assert(sizeof(MetalDeformParams) % 16 == 0,
                "MetalDeformParams size must be a multiple of 16 bytes.");

  static const char* kMetalDPDShaders = R"(
#include <metal_stdlib>
using namespace metal;

constant bool kIsOrthogonal [[function_constant(0)]];
constant bool kComputeStress [[function_constant(1)]];
constant bool kHasNoise [[function_constant(2)]];
constant bool kAssumeBoxLargeEnough [[function_constant(3)]];
constant bool kUsePairTable [[function_constant(4)]];
constant bool kAddSortedForces [[function_constant(5)]];
constant bool kClearInput [[function_constant(6)]];

constant uint kHitBufCap = 8u;

struct MetalSimParams {
    float3x3 H;
    float3x3 Hinv;
    float3x3 Hred;
    float3x3 HredInv;
    float3 origin;
    float3 boxL;
    float3 invBoxL;
    uint3 nCells;
    int3 halfSpan;
    float4 voronoiVecs[13];
    float safeInscribedRadiusSq;
    uint fullAxisMask;
    uint numAtoms;
    uint totalCells;
    float A;
    float gamma;
    float k;
    float dt;
    float halfDt;
    float lambdaDt;
    float cutoffSq;
    float invCutoff;
    uint stepLo;
    uint stepHi;
    uint seed0;
    uint seed1;
    uint numSlipAtoms;
    float bondRestLength;
    uint numPairTypes;
    uint conservativeVirialOnly;
    float randScale;
    float randBias;
};

struct MetalDeformParams {
    float3x3 F;
    float3x3 newH;
    float3x3 newHinv;
    float3 oldOrigin;
    float3 newOrigin;
    uint count;
    uint pad0;
    uint pad1;
    uint pad2;
};

inline float3 handle_pbc_orthogonal(float3 dr, constant MetalSimParams& params)
{
    return dr - params.boxL * rint(dr * params.invBoxL);
}

inline float3 handle_pbc_triclinic(float3 dr, constant MetalSimParams& params)
{
    float3 n = rint(params.HredInv * dr);
    float3 v = dr - params.Hred * n;
    if (dot(v, v) <= params.safeInscribedRadiusSq) {
        return v;
    }
    bool improved = true;
    for (int pass = 0; pass < 16 && improved; ++pass) {
        improved = false;
        for (int m = 0; m < 13; ++m) {
            float4 vw = params.voronoiVecs[m];
            float3 w = vw.xyz;
            float halfNormSq = vw.w;
            float d = dot(v, w);
            if (fabs(d) > halfNormSq * (1.0f + 1e-6f)) {
                float q = rint(d / (2.0f * halfNormSq));
                if (q != 0.0f) {
                    v -= q * w;
                    improved = true;
                }
            }
        }
    }
    return v;
}

inline uint pair_rng_saru(uint lo, uint hi, uint stepLo, uint stepHi, uint seed0, uint seed1)
{
    uint h = (lo ^ seed0) * 0x27D4EB2Du;
    uint w = (stepLo ^ seed1) * 0x9E3779B9u + (stepHi ^ 0x243F6A88u);
    h ^= h >> 15;
    h += (hi ^ ((w << 7) | (w >> 25))) * 0x165667B1u;
    h ^= h >> 16;
    h *= 0x85EBCA6Bu;
    h ^= h >> 13;
    h *= 0xC2B2AE35u;
    h ^= h >> 16;
    return h;
}

inline void reduce_stress6(
    float s_xx,
    float s_yy,
    float s_zz,
    float s_xy,
    float s_xz,
    float s_yz,
    threadgroup float* shared,
    device float* partialOut,
    uint tg_id,
    uint simd_lane,
    uint simd_id,
    uint simd_width,
    uint tg_size)
{
    uint num_simd_groups = (tg_size + simd_width - 1u) / simd_width;
    float vals[6] = { s_xx, s_yy, s_zz, s_xy, s_xz, s_yz };
    for (uint c = 0u; c < 6u; ++c) {
        float v = simd_sum(vals[c]);
        if (simd_lane == 0u) {
            shared[simd_id * 6u + c] = v;
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (simd_id == 0u) {
        for (uint c = 0u; c < 6u; ++c) {
            float sum = 0.0f;
            for (uint k = simd_lane; k < num_simd_groups; k += simd_width) {
                sum += shared[k * 6u + c];
            }
            sum = simd_sum(sum);
            if (simd_lane == 0u) {
                partialOut[tg_id * 6u + c] = sum;
            }
        }
    }
}

inline uint3 cell_coords_for_pos(float3 pos, constant MetalSimParams& params)
{
    float3 rel = pos - params.origin;
    float3 frac = kIsOrthogonal ? (rel * params.invBoxL) : (params.HredInv * rel);
    frac -= floor(frac);
    frac.x = (frac.x >= 1.0f || frac.x < 0.0f) ? 0.0f : frac.x;
    frac.y = (frac.y >= 1.0f || frac.y < 0.0f) ? 0.0f : frac.y;
    frac.z = (frac.z >= 1.0f || frac.z < 0.0f) ? 0.0f : frac.z;
    int3 c = int3(floor(frac * float3(params.nCells)));
    c = clamp(c, int3(0), int3(params.nCells) - 1);
    return uint3(c);
}

inline void count_cell_for_pos(
    float3 pos,
    uint i,
    device atomic_uint* cellCounts,
    device uint* atomFlatCell,
    device uint* atomLocalSlot,
    constant MetalSimParams& params)
{
    uint3 c = cell_coords_for_pos(pos, params);
    uint flatCell = c.x + (c.y + c.z * params.nCells.y) * params.nCells.x;
    atomFlatCell[i] = flatCell;
    atomLocalSlot[i] = atomic_fetch_add_explicit(&cellCounts[flatCell], 1u, memory_order_relaxed);
}

inline float3 compute_spring_force_for_atom(
    float3 posI,
    int3 imgI,
    uint start,
    uint end,
    device const float4* wrappedPos,
    device const int4* imageFlags,
    device const uint* adjPartner,
    device const int4* adjImage,
    constant MetalSimParams& params,
    float restLength,
    thread float& s_xx,
    thread float& s_yy,
    thread float& s_zz,
    thread float& s_xy,
    thread float& s_xz,
    thread float& s_yz)
{
    float3 f = float3(0.0f);
    for (uint e = start; e < end; ++e) {
        uint j = adjPartner[e];
        // sum the images as integers: far-diffused chains have large images that
        // cancel, which would cost float precision after multiplying with H
        int3 dImg = imageFlags[j].xyz - imgI + adjImage[e].xyz;
        float3 dImgF = float3(dImg);
        float3 boxOff = kIsOrthogonal ? (params.boxL * dImgF) : (params.H * dImgF);
        float3 dr = (wrappedPos[j].xyz - posI) + boxOff;
        if (kAssumeBoxLargeEnough) {
            if (kIsOrthogonal) {
                dr = handle_pbc_orthogonal(dr, params);
            } else {
                dr = handle_pbc_triclinic(dr, params);
            }
        }
        // U = k/2 (|r| - r0)^2  ->  F = k (1 - r0/|r|) r
        float kEff = params.k;
        if (restLength > 0.0f) {
            float r2 = dot(dr, dr);
            kEff *= (r2 > 0.0f) ? (1.0f - restLength * rsqrt(r2)) : 0.0f;
        }
        f += kEff * dr;
        if (kComputeStress) {
            float factor = -0.5f * kEff;
            s_xx += factor * dr.x * dr.x;
            s_yy += factor * dr.y * dr.y;
            s_zz += factor * dr.z * dr.z;
            s_xy += factor * dr.x * dr.y;
            s_xz += factor * dr.x * dr.z;
            s_yz += factor * dr.y * dr.z;
        }
    }
    return f;
}

inline float3 verlet1_step_core(
    uint i,
    float3 v,
    float3 f,
    device float4* wrappedPos,
    device int4* imageFlags,
    device float4* vel,
    device float4* velPlus,
    constant MetalSimParams& params)
{
    float3 vPlus = v + params.halfDt * f;
    velPlus[i] = float4(vPlus, 0.0f);
    vel[i] = float4(v + params.lambdaDt * f, 0.0f);

    float3 pos = wrappedPos[i].xyz + params.dt * vPlus;
    int3 dn;
    if (kIsOrthogonal) {
        float3 frac = (pos - params.origin) * params.invBoxL;
        dn = int3(floor(frac));
        pos -= params.boxL * float3(dn);
    } else {
        float3 frac = params.Hinv * (pos - params.origin);
        dn = int3(floor(frac));
        pos -= params.H * float3(dn);
    }
    wrappedPos[i] = float4(pos, 0.0f);
    imageFlags[i] = int4(imageFlags[i].xyz + dn, 0);
    return pos;
}

inline float3 deform_position_core(
    uint i,
    device float4* wrappedPos,
    device int4* imageFlags,
    constant MetalDeformParams& params)
{
    float3 wTemp = params.newOrigin + params.F * (wrappedPos[i].xyz - params.oldOrigin);
    float3 frac = params.newHinv * (wTemp - params.newOrigin);
    int3 dn = int3(floor(frac));
    float3 wNew = wTemp - params.newH * float3(dn);
    wrappedPos[i] = float4(wNew, 0.0f);
    imageFlags[i] = int4(imageFlags[i].xyz + dn, 0);
    return wNew;
}

// ============================================================================
// Cell List & Spatial Sorting Kernels
// ============================================================================

kernel void dpd_count_cells(
    device const float4* wrappedPos [[buffer(0)]],
    device atomic_uint* cellCounts [[buffer(1)]],
    device uint* atomFlatCell [[buffer(2)]],
    device uint* atomLocalSlot [[buffer(3)]],
    constant MetalSimParams& params [[buffer(4)]],
    uint i [[thread_position_in_grid]])
{
    if (i >= params.numAtoms) return;
    count_cell_for_pos(wrappedPos[i].xyz, i, cellCounts, atomFlatCell, atomLocalSlot, params);
}

kernel void dpd_scan_blocks(
    device uint* input [[buffer(0)]],
    device uint* output [[buffer(1)]],
    device uint* blockSums [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint lid [[thread_position_in_threadgroup]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint num_simd_groups [[simdgroups_per_threadgroup]])
{
    uint idx0 = tg_id * 1024u + 4u * lid;
    uint idx1 = idx0 + 1u;
    uint idx2 = idx0 + 2u;
    uint idx3 = idx0 + 3u;
    uint v0 = (idx0 < n) ? input[idx0] : 0u;
    uint v1 = (idx1 < n) ? input[idx1] : 0u;
    uint v2 = (idx2 < n) ? input[idx2] : 0u;
    uint v3 = (idx3 < n) ? input[idx3] : 0u;
    if (kClearInput) {
        if (idx0 < n) input[idx0] = 0u;
        if (idx1 < n) input[idx1] = 0u;
        if (idx2 < n) input[idx2] = 0u;
        if (idx3 < n) input[idx3] = 0u;
    }
    uint sum01 = v0 + v1;
    uint sum012 = sum01 + v2;
    uint quadSum = sum012 + v3;
    uint simdExcl = simd_prefix_exclusive_sum(quadSum);
    uint simdTot = simd_sum(quadSum);
    threadgroup uint sgTotals[32];
    if (simd_lane == 0u) {
        sgTotals[simd_id] = simdTot;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (simd_id == 0u) {
        uint sgVal = (simd_lane < num_simd_groups) ? sgTotals[simd_lane] : 0u;
        uint sgExcl = simd_prefix_exclusive_sum(sgVal);
        if (simd_lane < num_simd_groups) {
            sgTotals[simd_lane] = sgExcl;
        }
        uint blockTot = simd_sum(sgVal);
        if (simd_lane == 0u) {
            blockSums[tg_id] = blockTot;
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    uint baseExcl = sgTotals[simd_id] + simdExcl;
    if (idx0 < n) output[idx0] = baseExcl;
    if (idx1 < n) output[idx1] = baseExcl + v0;
    if (idx2 < n) output[idx2] = baseExcl + sum01;
    if (idx3 < n) output[idx3] = baseExcl + sum012;
}

kernel void dpd_scan_add_block_sums(
    device uint* output [[buffer(0)]],
    device const uint* blockSums [[buffer(1)]],
    constant uint& n [[buffer(2)]],
    uint lid [[thread_position_in_threadgroup]],
    uint tg_id [[threadgroup_position_in_grid]])
{
    if (tg_id == 0u) return;
    uint bsum = blockSums[tg_id];
    uint base = tg_id * 1024u;
    uint idx0 = base + lid;
    uint idx1 = base + lid + 256u;
    uint idx2 = base + lid + 512u;
    uint idx3 = base + lid + 768u;
    if (idx0 < n) output[idx0] += bsum;
    if (idx1 < n) output[idx1] += bsum;
    if (idx2 < n) output[idx2] += bsum;
    if (idx3 < n) output[idx3] += bsum;
}

// ============================================================================
// Bond Force Kernel (Zero-Atomic CSR Adjacency) & Fused Scatter
// ============================================================================

kernel void dpd_bond_forces(
    device const float4* wrappedPos [[buffer(0)]],
    device const int4* imageFlags [[buffer(1)]],
    device const uint* atomBondOffsets [[buffer(2)]],
    device const uint* bondAdjPartner [[buffer(3)]],
    device const int4* bondAdjImage [[buffer(4)]],
    device float4* forces [[buffer(5)]],
    device float* partialStress [[buffer(6)]],
    constant MetalSimParams& params [[buffer(7)]],
    uint i [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint simd_width [[threads_per_simdgroup]],
    uint tg_size [[threads_per_threadgroup]])
{
    threadgroup float shared[32u * 6u];

    float s_xx = 0.0f;
    float s_yy = 0.0f;
    float s_zz = 0.0f;
    float s_xy = 0.0f;
    float s_xz = 0.0f;
    float s_yz = 0.0f;

    if (i < params.numAtoms) {
        float3 posI = wrappedPos[i].xyz;
        int3 imgI = imageFlags[i].xyz;
        uint start = atomBondOffsets[i];
        uint end = atomBondOffsets[i + 1u];
        float3 f = compute_spring_force_for_atom(
            posI, imgI, start, end,
            wrappedPos, imageFlags, bondAdjPartner, bondAdjImage, params,
            params.bondRestLength,
            s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);
        forces[i] = float4(f, 0.0f);
    }

    if (kComputeStress) {
        reduce_stress6(s_xx, s_yy, s_zz, s_xy, s_xz, s_yz,
                       shared, partialStress, tg_id, simd_lane, simd_id, simd_width, tg_size);
    }
}

kernel void dpd_bond_forces_and_scatter(
    device const float4* wrappedPos [[buffer(0)]],
    device const int4* imageFlags [[buffer(1)]],
    device const uint* atomBondOffsets [[buffer(2)]],
    device const uint* bondAdjPartner [[buffer(3)]],
    device const int4* bondAdjImage [[buffer(4)]],
    device float4* forces [[buffer(5)]],
    device float* partialStress [[buffer(6)]],
    device const uint* cellOffsets [[buffer(7)]],
    device const uint* atomFlatCell [[buffer(8)]],
    device const uint* atomLocalSlot [[buffer(9)]],
    device const float4* vel [[buffer(10)]],
    device float4* sortedPos [[buffer(11)]],
    device float4* sortedVel [[buffer(12)]],
    device uint* atomSortedIdx [[buffer(13)]],
    device float* sortedForces [[buffer(14)]],
    device const uint* atomTypeIdx [[buffer(15)]],
    constant MetalSimParams& params [[buffer(16)]],
    uint i [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint simd_width [[threads_per_simdgroup]],
    uint tg_size [[threads_per_threadgroup]])
{
    threadgroup float shared[32u * 6u];

    float s_xx = 0.0f;
    float s_yy = 0.0f;
    float s_zz = 0.0f;
    float s_xy = 0.0f;
    float s_xz = 0.0f;
    float s_yz = 0.0f;

    if (i < params.numAtoms) {
        float3 posI = wrappedPos[i].xyz;
        int3 imgI = imageFlags[i].xyz;
        uint start = atomBondOffsets[i];
        uint end = atomBondOffsets[i + 1u];
        float3 f = compute_spring_force_for_atom(
            posI, imgI, start, end,
            wrappedPos, imageFlags, bondAdjPartner, bondAdjImage, params,
            params.bondRestLength,
            s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);
        forces[i] = float4(f, 0.0f);

        uint dest = cellOffsets[atomFlatCell[i]] + atomLocalSlot[i];
        sortedPos[dest] = float4(posI, as_type<float>(i));
        float4 velI = vel[i];
        if (kUsePairTable) {
            velI.w = as_type<float>(atomTypeIdx[i]);
        }
        sortedVel[dest] = velI;
        atomSortedIdx[i] = dest;
        uint sfBase = 3u * dest;
        sortedForces[sfBase + 0u] = 0.0f;
        sortedForces[sfBase + 1u] = 0.0f;
        sortedForces[sfBase + 2u] = 0.0f;
    }

    if (kComputeStress) {
        reduce_stress6(s_xx, s_yy, s_zz, s_xy, s_xz, s_yz,
                       shared, partialStress, tg_id, simd_lane, simd_id, simd_width, tg_size);
    }
}

kernel void dpd_slipspring_forces(
    device const float4* wrappedPos [[buffer(0)]],
    device const int4* imageFlags [[buffer(1)]],
    device const uint* slipAtomIdx [[buffer(2)]],
    device const uint* slipAtomOffsets [[buffer(3)]],
    device const uint* slipAdjPartner [[buffer(4)]],
    device const int4* slipAdjImage [[buffer(5)]],
    device float4* forces [[buffer(6)]],
    device float* partialStressSlip [[buffer(7)]],
    constant MetalSimParams& params [[buffer(8)]],
    uint idx [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint simd_width [[threads_per_simdgroup]],
    uint tg_size [[threads_per_threadgroup]])
{
    threadgroup float shared[32u * 6u];

    float s_xx = 0.0f;
    float s_yy = 0.0f;
    float s_zz = 0.0f;
    float s_xy = 0.0f;
    float s_xz = 0.0f;
    float s_yz = 0.0f;

    if (idx < params.numSlipAtoms) {
        uint i = slipAtomIdx[idx];
        float3 posI = wrappedPos[i].xyz;
        int3 imgI = imageFlags[i].xyz;
        uint start = slipAtomOffsets[idx];
        uint end = slipAtomOffsets[idx + 1u];
        float3 f = compute_spring_force_for_atom(
            posI, imgI, start, end,
            wrappedPos, imageFlags, slipAdjPartner, slipAdjImage, params,
            0.0f,
            s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);
        forces[i] += float4(f, 0.0f);
    }

    if (kComputeStress) {
        reduce_stress6(s_xx, s_yy, s_zz, s_xy, s_xz, s_yz,
                       shared, partialStressSlip, tg_id, simd_lane, simd_id, simd_width, tg_size);
    }
}

// ============================================================================
// DPD Pair Force Kernels (Half-Shell Atomic + Full-Neighbor Fallback + Saru RNG)
// ============================================================================

struct PairForce {
    float3 force;
    // the virial is this factor times the dyadic product of dr with itself
    float virialFactor;
};

// Force on bead i from bead j, with dr pointing from j to i
inline PairForce compute_pair_force(
    float3 dr,
    float r2,
    uint origI,
    uint origJ,
    float3 velI,
    float4 velJ4,
    uint pairRowI,
    device const float* pairATable,
    constant MetalSimParams& params)
{
    float invR = rsqrt(r2);
    float r = r2 * invR;
    float wR = 1.0f - r * params.invCutoff;
    float aij = kUsePairTable
        ? pairATable[pairRowI + as_type<uint>(velJ4.w)]
        : params.A;
    float f_cons = aij * wR;
    float vDotDr = dot(dr, velI - velJ4.xyz);
    float f_mag = f_cons - params.gamma * (wR * wR) * vDotDr * invR;
    if (kHasNoise) {
        uint lo = min(origI, origJ);
        uint hi = max(origI, origJ);
        uint c0 = pair_rng_saru(lo, hi, params.stepLo, params.stepHi, params.seed0, params.seed1);
        f_mag += wR * fma(float(c0 >> 8), params.randScale, params.randBias);
    }
    float f_vir = params.conservativeVirialOnly != 0u ? f_cons : f_mag;
    return { (f_mag * invR) * dr, f_vir * invR };
}

inline void add_virial(
    float factor,
    float3 dr,
    thread float& s_xx,
    thread float& s_yy,
    thread float& s_zz,
    thread float& s_xy,
    thread float& s_xz,
    thread float& s_yz)
{
    s_xx += factor * dr.x * dr.x;
    s_yy += factor * dr.y * dr.y;
    s_zz += factor * dr.z * dr.z;
    s_xy += factor * dr.x * dr.y;
    s_xz += factor * dr.x * dr.z;
    s_yz += factor * dr.y * dr.z;
}

// The pair force on atom i, which is stored in the order of the sorted beads
inline float3 load_sorted_force(
    device const float* sortedForces,
    device const uint* atomSortedIdx,
    uint i)
{
    uint base = 3u * atomSortedIdx[i];
    return float3(sortedForces[base + 0u],
                  sortedForces[base + 1u],
                  sortedForces[base + 2u]);
}

inline void flush_hits_full(
    uint nHits,
    thread const uint* hitP,
    thread const float3* hitDr,
    thread const float* hitR2,
    uint origI,
    float3 velI,
    uint pairRowI,
    device const float4* sortedPos,
    device const float4* sortedVel,
    device const float* pairATable,
    constant MetalSimParams& params,
    thread float3& f_pair,
    thread float& s_xx,
    thread float& s_yy,
    thread float& s_zz,
    thread float& s_xy,
    thread float& s_xz,
    thread float& s_yz)
{
    for (uint h = 0u; h < nHits; ++h) {
        uint p = hitP[h];
        float3 dr = hitDr[h];
        PairForce pf = compute_pair_force(dr, hitR2[h], origI, as_type<uint>(sortedPos[p].w),
                                          velI, sortedVel[p], pairRowI, pairATable, params);
        f_pair += pf.force;
        if (kComputeStress) {
            // each pair is visited from both of its beads
            add_virial(0.5f * pf.virialFactor, dr, s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);
        }
    }
}

kernel void dpd_pair_forces(
    device const float4* sortedPos [[buffer(0)]],
    device const float4* sortedVel [[buffer(1)]],
    device const uint* cellOffsets [[buffer(2)]],
    device float* sortedForces [[buffer(3)]],
    device float* partialStress [[buffer(4)]],
    constant MetalSimParams& params [[buffer(5)]],
    device const float* pairATable [[buffer(6)]],
    uint s [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint simd_width [[threads_per_simdgroup]],
    uint tg_size [[threads_per_threadgroup]])
{
    threadgroup float shared[32u * 6u];

    float s_xx = 0.0f;
    float s_yy = 0.0f;
    float s_zz = 0.0f;
    float s_xy = 0.0f;
    float s_xz = 0.0f;
    float s_yz = 0.0f;

    if (s < params.numAtoms) {
        float4 posI4 = sortedPos[s];
        float3 posI = posI4.xyz;
        uint origI = as_type<uint>(posI4.w);
        float4 velI4 = sortedVel[s];
        float3 velI = velI4.xyz;
        uint3 c = cell_coords_for_pos(posI, params);
        int3 nCellsI = int3(params.nCells);

        int zStart = (params.fullAxisMask & 4u) ? 0 : (int(c.z) - params.halfSpan.z);
        int zEnd   = (params.fullAxisMask & 4u) ? nCellsI.z : (int(c.z) + params.halfSpan.z + 1);
        int yStart = (params.fullAxisMask & 2u) ? 0 : (int(c.y) - params.halfSpan.y);
        int yEnd   = (params.fullAxisMask & 2u) ? nCellsI.y : (int(c.y) + params.halfSpan.y + 1);
        int xStart = (params.fullAxisMask & 1u) ? 0 : (int(c.x) - params.halfSpan.x);
        int xEnd   = (params.fullAxisMask & 1u) ? nCellsI.x : (int(c.x) + params.halfSpan.x + 1);

        float3 f_pair = float3(0.0f);
        const uint pairRowI = kUsePairTable ? as_type<uint>(velI4.w) * params.numPairTypes : 0u;

        uint hitP[kHitBufCap];
        float3 hitDr[kHitBufCap];
        float hitR2[kHitBufCap];
        uint nHits = 0u;

        for (int kz = zStart; kz < zEnd; ++kz) {
            int nz = kz;
            if (nz < 0) nz += nCellsI.z;
            else if (nz >= nCellsI.z) nz -= nCellsI.z;
            uint zOff = uint(nz) * params.nCells.y;

            for (int ky = yStart; ky < yEnd; ++ky) {
                int ny = ky;
                if (ny < 0) ny += nCellsI.y;
                else if (ny >= nCellsI.y) ny -= nCellsI.y;
                uint yzOff = (uint(ny) + zOff) * params.nCells.x;

                for (int kx = xStart; kx < xEnd; ++kx) {
                    int nx = kx;
                    if (nx < 0) nx += nCellsI.x;
                    else if (nx >= nCellsI.x) nx -= nCellsI.x;
                    uint neighCell = uint(nx) + yzOff;
                    uint startP = cellOffsets[neighCell];
                    uint endP = cellOffsets[neighCell + 1u];

                    for (uint p = startP; p < endP; ++p) {
                        if (p == s) continue;
                        float3 dr = posI - sortedPos[p].xyz;
                        if (kIsOrthogonal) {
                            dr = handle_pbc_orthogonal(dr, params);
                        } else {
                            dr = handle_pbc_triclinic(dr, params);
                        }
                        float r2 = dot(dr, dr);
                        if (r2 > 0.0f && r2 < params.cutoffSq) {
                            hitP[nHits] = p;
                            hitDr[nHits] = dr;
                            hitR2[nHits] = r2;
                            ++nHits;
                            if (nHits == kHitBufCap) {
                                flush_hits_full(nHits, hitP, hitDr, hitR2, origI, velI, pairRowI,
                                                sortedPos, sortedVel, pairATable, params, f_pair,
                                                s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);
                                nHits = 0u;
                            }
                        }
                    }
                }
            }
        }

        if (nHits > 0u) {
            flush_hits_full(nHits, hitP, hitDr, hitR2, origI, velI, pairRowI,
                            sortedPos, sortedVel, pairATable, params, f_pair,
                            s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);
        }

        sortedForces[3u * s + 0u] = f_pair.x;
        sortedForces[3u * s + 1u] = f_pair.y;
        sortedForces[3u * s + 2u] = f_pair.z;
    }

    if (kComputeStress) {
        reduce_stress6(s_xx, s_yy, s_zz, s_xy, s_xz, s_yz,
                       shared, partialStress, tg_id, simd_lane, simd_id, simd_width, tg_size);
    }
}

inline void eval_range_halfshell(
    uint startP,
    uint endP,
    float3 posI_shifted,
    uint origI,
    float3 velI,
    uint pairRowI,
    device const float4* sortedPos,
    device const float4* sortedVel,
    device atomic_float* sortedForces,
    device const float* pairATable,
    constant MetalSimParams& params,
    thread float3& f_self,
    thread float& s_xx,
    thread float& s_yy,
    thread float& s_zz,
    thread float& s_xy,
    thread float& s_xz,
    thread float& s_yz)
{
    for (uint p = startP; p < endP; ++p) {
        float4 posJ4 = sortedPos[p];
        float3 dr = posI_shifted - posJ4.xyz;
        if (!kIsOrthogonal) {
            dr = handle_pbc_triclinic(dr, params);
        }
        float r2 = dot(dr, dr);
        if (r2 > 0.0f && r2 < params.cutoffSq) {
            PairForce pf = compute_pair_force(dr, r2, origI, as_type<uint>(posJ4.w),
                                              velI, sortedVel[p], pairRowI, pairATable, params);
            f_self += pf.force;
            uint pBase = 3u * p;
            atomic_fetch_add_explicit(&sortedForces[pBase + 0u], -pf.force.x, memory_order_relaxed);
            atomic_fetch_add_explicit(&sortedForces[pBase + 1u], -pf.force.y, memory_order_relaxed);
            atomic_fetch_add_explicit(&sortedForces[pBase + 2u], -pf.force.z, memory_order_relaxed);
            if (kComputeStress) {
                add_virial(pf.virialFactor, dr, s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);
            }
        }
    }
}

kernel void dpd_pair_forces_halfshell(
    device const float4* sortedPos [[buffer(0)]],
    device const float4* sortedVel [[buffer(1)]],
    device const uint* cellOffsets [[buffer(2)]],
    device atomic_float* sortedForces [[buffer(3)]],
    device float* partialStress [[buffer(4)]],
    constant MetalSimParams& params [[buffer(5)]],
    device const float* pairATable [[buffer(6)]],
    uint s [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint simd_width [[threads_per_simdgroup]],
    uint tg_size [[threads_per_threadgroup]])
{
    threadgroup float shared[32u * 6u];

    float s_xx = 0.0f;
    float s_yy = 0.0f;
    float s_zz = 0.0f;
    float s_xy = 0.0f;
    float s_xz = 0.0f;
    float s_yz = 0.0f;

    if (s < params.numAtoms) {
        float4 posI4 = sortedPos[s];
        float3 posI = posI4.xyz;
        uint origI = as_type<uint>(posI4.w);
        float4 velI4 = sortedVel[s];
        float3 velI = velI4.xyz;
        uint3 c = cell_coords_for_pos(posI, params);
        uint nxU = params.nCells.x;
        int nCellsY = int(params.nCells.y);
        int nCellsZ = int(params.nCells.z);

        float3 f_self = float3(0.0f);
        const uint pairRowI = kUsePairTable ? as_type<uint>(velI4.w) * params.numPairTypes : 0u;

        // 1. Own cell: only pairs p > s
        uint ownYZ = (c.y + c.z * params.nCells.y) * nxU;
        uint ownCell = ownYZ + c.x;
        eval_range_halfshell(s + 1u, cellOffsets[ownCell + 1u], posI,
                             origI, velI, pairRowI, sortedPos, sortedVel,
                             sortedForces, pairATable, params, f_self,
                             s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);

        // 2. Forward x-neighbor: (dx = +1, dy = 0, dz = 0)
        bool wrapXPlus = (c.x + 1u == nxU);
        uint nextX = wrapXPlus ? 0u : (c.x + 1u);
        uint pxCell = ownYZ + nextX;
        float3 posIPx = posI;
        if (kIsOrthogonal && wrapXPlus) {
            posIPx.x -= params.boxL.x;
        }
        eval_range_halfshell(cellOffsets[pxCell], cellOffsets[pxCell + 1u], posIPx,
                             origI, velI, pairRowI, sortedPos, sortedVel,
                             sortedForces, pairATable, params, f_self,
                             s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);

        // 3. Four forward (dz, dy) rows coalesced along contiguous x:
        //    (dz=0, dy=+1), (dz=+1, dy=-1), (dz=+1, dy=0), (dz=+1, dy=+1)
        const int rowDy[4] = { 1, -1, 0, 1 };
        const int rowDz[4] = { 0,  1, 1, 1 };
        // the cells c.x - 1 to c.x + 1; at an edge, one of them is wrapped
        bool atLeftX = (c.x == 0u);
        uint xBegin = atLeftX ? 0u : (c.x - 1u);
        uint xEnd = min(c.x + 2u, nxU);

        for (uint ri = 0u; ri < 4u; ++ri) {
            int ky = int(c.y) + rowDy[ri];
            int kz = int(c.z) + rowDz[ri];
            float shiftY = 0.0f;
            int ny = ky;
            if (ky < 0) {
                ny += nCellsY;
                shiftY = params.boxL.y;
            } else if (ky >= nCellsY) {
                ny -= nCellsY;
                shiftY = -params.boxL.y;
            }
            float shiftZ = 0.0f;
            int nz = kz;
            if (kz >= nCellsZ) {
                nz -= nCellsZ;
                shiftZ = -params.boxL.z;
            }
            uint yzBase = (uint(ny) + uint(nz) * params.nCells.y) * nxU;
            float3 posIRow = kIsOrthogonal ? (posI + float3(0.0f, shiftY, shiftZ)) : posI;

            eval_range_halfshell(cellOffsets[yzBase + xBegin],
                                 cellOffsets[yzBase + xEnd],
                                 posIRow, origI, velI, pairRowI,
                                 sortedPos, sortedVel, sortedForces, pairATable,
                                 params, f_self, s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);
            if (atLeftX || wrapXPlus) {
                uint wrappedCell = yzBase + (atLeftX ? (nxU - 1u) : 0u);
                float3 posIWrap = posIRow;
                if (kIsOrthogonal) {
                    posIWrap.x += atLeftX ? params.boxL.x : -params.boxL.x;
                }
                eval_range_halfshell(cellOffsets[wrappedCell],
                                     cellOffsets[wrappedCell + 1u],
                                     posIWrap, origI, velI, pairRowI,
                                     sortedPos, sortedVel, sortedForces, pairATable,
                                     params, f_self, s_xx, s_yy, s_zz, s_xy, s_xz, s_yz);
            }
        }

        if (f_self.x != 0.0f || f_self.y != 0.0f || f_self.z != 0.0f) {
            uint sBase = 3u * s;
            atomic_fetch_add_explicit(&sortedForces[sBase + 0u], f_self.x, memory_order_relaxed);
            atomic_fetch_add_explicit(&sortedForces[sBase + 1u], f_self.y, memory_order_relaxed);
            atomic_fetch_add_explicit(&sortedForces[sBase + 2u], f_self.z, memory_order_relaxed);
        }
    }

    if (kComputeStress) {
        reduce_stress6(s_xx, s_yy, s_zz, s_xy, s_xz, s_yz,
                       shared, partialStress, tg_id, simd_lane, simd_id, simd_width, tg_size);
    }
}

kernel void dpd_apply_sorted_forces(
    device float4* forces [[buffer(0)]],
    device const float* sortedForces [[buffer(1)]],
    device const uint* atomSortedIdx [[buffer(2)]],
    constant uint& numAtoms [[buffer(3)]],
    uint i [[thread_position_in_grid]])
{
    if (i >= numAtoms) return;
    forces[i] += float4(load_sorted_force(sortedForces, atomSortedIdx, i), 0.0f);
}

// ============================================================================
// Modified Velocity-Verlet & Box Deformation Kernels
// ============================================================================

kernel void dpd_verlet_step1(
    device float4* wrappedPos [[buffer(0)]],
    device int4* imageFlags [[buffer(1)]],
    device float4* vel [[buffer(2)]],
    device float4* velPlus [[buffer(3)]],
    device const float4* forces [[buffer(4)]],
    constant MetalSimParams& params [[buffer(5)]],
    uint i [[thread_position_in_grid]])
{
    if (i >= params.numAtoms) return;
    verlet1_step_core(i, vel[i].xyz, forces[i].xyz, wrappedPos, imageFlags, vel, velPlus, params);
}

kernel void dpd_verlet1_count_cells(
    device float4* wrappedPos [[buffer(0)]],
    device int4* imageFlags [[buffer(1)]],
    device float4* vel [[buffer(2)]],
    device float4* velPlus [[buffer(3)]],
    device const float4* forces [[buffer(4)]],
    device atomic_uint* cellCounts [[buffer(5)]],
    device uint* atomFlatCell [[buffer(6)]],
    device uint* atomLocalSlot [[buffer(7)]],
    constant MetalSimParams& params [[buffer(8)]],
    uint i [[thread_position_in_grid]])
{
    if (i >= params.numAtoms) return;
    float3 pos = verlet1_step_core(i, vel[i].xyz, forces[i].xyz, wrappedPos, imageFlags, vel, velPlus, params);
    count_cell_for_pos(pos, i, cellCounts, atomFlatCell, atomLocalSlot, params);
}

kernel void dpd_verlet2_verlet1_count_cells(
    device float4* wrappedPos [[buffer(0)]],
    device int4* imageFlags [[buffer(1)]],
    device float4* vel [[buffer(2)]],
    device float4* velPlus [[buffer(3)]],
    device const float4* forces [[buffer(4)]],
    device atomic_uint* cellCounts [[buffer(5)]],
    device uint* atomFlatCell [[buffer(6)]],
    device uint* atomLocalSlot [[buffer(7)]],
    device const float* sortedForces [[buffer(8)]],
    device const uint* atomSortedIdx [[buffer(9)]],
    constant MetalSimParams& params [[buffer(10)]],
    uint i [[thread_position_in_grid]])
{
    if (i >= params.numAtoms) return;
    float3 f = forces[i].xyz + load_sorted_force(sortedForces, atomSortedIdx, i);
    float3 v = velPlus[i].xyz + params.halfDt * f;
    float3 pos = verlet1_step_core(i, v, f, wrappedPos, imageFlags, vel, velPlus, params);
    count_cell_for_pos(pos, i, cellCounts, atomFlatCell, atomLocalSlot, params);
}

kernel void dpd_verlet_step2(
    device float4* vel [[buffer(0)]],
    device const float4* velPlus [[buffer(1)]],
    device float4* forces [[buffer(2)]],
    device float* partialStressKin [[buffer(3)]],
    device const float* sortedForces [[buffer(4)]],
    device const uint* atomSortedIdx [[buffer(5)]],
    constant MetalSimParams& params [[buffer(6)]],
    uint i [[thread_position_in_grid]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint simd_lane [[thread_index_in_simdgroup]],
    uint simd_id [[simdgroup_index_in_threadgroup]],
    uint simd_width [[threads_per_simdgroup]],
    uint tg_size [[threads_per_threadgroup]])
{
    threadgroup float shared[32u * 6u];

    float s_xx = 0.0f;
    float s_yy = 0.0f;
    float s_zz = 0.0f;
    float s_xy = 0.0f;
    float s_xz = 0.0f;
    float s_yz = 0.0f;

    if (i < params.numAtoms) {
        float3 f = forces[i].xyz;
        if (kAddSortedForces) {
            f += load_sorted_force(sortedForces, atomSortedIdx, i);
            forces[i] = float4(f, 0.0f);
        }
        float3 v = velPlus[i].xyz + params.halfDt * f;
        vel[i] = float4(v, 0.0f);
        if (kComputeStress) {
            s_xx = v.x * v.x;
            s_yy = v.y * v.y;
            s_zz = v.z * v.z;
            s_xy = v.x * v.y;
            s_xz = v.x * v.z;
            s_yz = v.y * v.z;
        }
    }

    if (kComputeStress) {
        reduce_stress6(s_xx, s_yy, s_zz, s_xy, s_xz, s_yz,
                       shared, partialStressKin, tg_id, simd_lane, simd_id, simd_width, tg_size);
    }
}

kernel void dpd_deform_positions(
    device float4* wrappedPos [[buffer(0)]],
    device int4* imageFlags [[buffer(1)]],
    constant MetalDeformParams& params [[buffer(2)]],
    uint i [[thread_position_in_grid]])
{
    if (i >= params.count) return;
    deform_position_core(i, wrappedPos, imageFlags, params);
}

kernel void dpd_deform_positions_count_cells(
    device float4* wrappedPos [[buffer(0)]],
    device int4* imageFlags [[buffer(1)]],
    device atomic_uint* cellCounts [[buffer(2)]],
    device uint* atomFlatCell [[buffer(3)]],
    device uint* atomLocalSlot [[buffer(4)]],
    constant MetalDeformParams& deformParams [[buffer(5)]],
    constant MetalSimParams& simParams [[buffer(6)]],
    uint i [[thread_position_in_grid]])
{
    if (i >= deformParams.count) return;
    float3 wNew = deform_position_core(i, wrappedPos, imageFlags, deformParams);
    count_cell_for_pos(wNew, i, cellCounts, atomFlatCell, atomLocalSlot, simParams);
}

kernel void dpd_verlet2_verlet1_deform_count_cells(
    device float4* wrappedPos [[buffer(0)]],
    device int4* imageFlags [[buffer(1)]],
    device float4* vel [[buffer(2)]],
    device float4* velPlus [[buffer(3)]],
    device const float4* forces [[buffer(4)]],
    device atomic_uint* cellCounts [[buffer(5)]],
    device uint* atomFlatCell [[buffer(6)]],
    device uint* atomLocalSlot [[buffer(7)]],
    device const float* sortedForces [[buffer(8)]],
    device const uint* atomSortedIdx [[buffer(9)]],
    constant MetalSimParams& prevSimParams [[buffer(10)]],
    constant MetalDeformParams& deformParams [[buffer(11)]],
    constant MetalSimParams& nextSimParams [[buffer(12)]],
    uint i [[thread_position_in_grid]])
{
    if (i >= prevSimParams.numAtoms) return;
    float3 f = forces[i].xyz + load_sorted_force(sortedForces, atomSortedIdx, i);
    float3 v = velPlus[i].xyz + prevSimParams.halfDt * f;
    verlet1_step_core(i, v, f, wrappedPos, imageFlags, vel, velPlus, prevSimParams);
    float3 wNew = deform_position_core(i, wrappedPos, imageFlags, deformParams);
    count_cell_for_pos(wNew, i, cellCounts, atomFlatCell, atomLocalSlot, nextSimParams);
}
)";

  inline simd_float3 toSimdFloat3(const Eigen::Vector3d& v)
  {
    return simd_make_float3(static_cast<float>(v[0]),
                            static_cast<float>(v[1]),
                            static_cast<float>(v[2]));
  }

  /** The 3-vector at the given index of x, y, z, x, ..., padded with zero. */
  inline simd_float4 toPaddedSimdFloat4(const Eigen::VectorXd& vectors,
                                        const Eigen::Index idx)
  {
    return simd_make_float4(toSimdFloat3(vectors.segment<3>(3 * idx)), 0.0f);
  }

  /** The buffer's float4 elements as columns. */
  inline Eigen::Map<const Eigen::Matrix4Xf> mapFloat4Buffer(
    id<MTLBuffer> buffer,
    const Eigen::Index numElements)
  {
    return { static_cast<const float*>([buffer contents]), 4, numElements };
  }

  inline simd_float3x3 toSimdFloat3x3(const Eigen::Matrix3d& m)
  {
    return simd_matrix(
      toSimdFloat3(m.col(0)), toSimdFloat3(m.col(1)), toSimdFloat3(m.col(2)));
  }

  /** The box images of a bond offset, which is always a lattice vector. */
  inline simd_int4 offsetToImage(const Eigen::VectorXd& bondBoxOffsets,
                                 const Eigen::Index bondIdx,
                                 const pylimer_tools::entities::Box& box)
  {
    const Eigen::Vector3d image =
      box.getInverseCellMatrix() * bondBoxOffsets.segment<3>(3 * bondIdx);
    const Eigen::Vector3d rounded = image.array().rint().matrix();
    RUNTIME_EXP_IFN((image - rounded).cwiseAbs().maxCoeff() < 1e-3,
                    "The periodic offset of bond " + std::to_string(bondIdx) +
                      " is not a lattice vector of the box.");
    return simd_make_int4(static_cast<int>(rounded[0]),
                          static_cast<int>(rounded[1]),
                          static_cast<int>(rounded[2]),
                          0);
  }

  inline size_t growCapacity(const size_t required, const size_t current)
  {
    return std::max(required, current + (current / 2));
  }

  /** Number of threadgroups of the kernels running over all atoms */
  inline uint32_t atomThreadgroupCount(const uint32_t nAtoms)
  {
    return (nAtoms + kThreadgroupSize - 1u) / kThreadgroupSize;
  }

  /** Number of threadgroups of the pair force kernels */
  inline uint32_t pairThreadgroupCount(const uint32_t nAtoms)
  {
    return (nAtoms + kPairThreadgroupSize - 1u) / kPairThreadgroupSize;
  }

  inline void validateForceParams(const MetalDPDForceParams& params)
  {
    INVALIDARG_EXP_IFN(std::isfinite(params.cutoff) && params.cutoff > 0.0,
                       "Cutoff must be finite and positive.");
    INVALIDARG_EXP_IFN(std::isfinite(params.dt) && params.dt > 0.0,
                       "Time step dt must be finite and positive.");
    INVALIDARG_EXP_IFN(std::isfinite(params.A) && std::isfinite(params.gamma) &&
                         std::isfinite(params.sigma) &&
                         std::isfinite(params.k) &&
                         std::isfinite(params.lambda),
                       "DPD force parameters must be finite.");
  }

  inline void setRngStep(MetalSimParams& simParams, const uint64_t step)
  {
    simParams.stepLo = static_cast<uint32_t>(step & 0xFFFFFFFFULL);
    simParams.stepHi = static_cast<uint32_t>((step >> 32) & 0xFFFFFFFFULL);
  }

  inline bool canUseHalfShell(const MetalSimParams& simParams)
  {
    return simParams.fullAxisMask == 0u && simParams.halfSpan.x == 1 &&
           simParams.halfSpan.y == 1 && simParams.halfSpan.z == 1 &&
           simParams.nCells.x >= 3u && simParams.nCells.y >= 3u &&
           simParams.nCells.z >= 3u;
  }

  inline MetalSimParams buildSimParams(const pylimer_tools::entities::Box& box,
                                       const MetalDPDForceParams& params,
                                       const uint32_t numAtoms,
                                       const uint32_t numSlipAtoms,
                                       const uint64_t stepCounter,
                                       const uint32_t seed0,
                                       const uint32_t seed1,
                                       const uint32_t numPairTypes)
  {
    const Eigen::Array3d perpL = box.getReducedPerpendicularThicknesses();
    const std::array<size_t, 3> dims =
      pylimer_tools::utils::computePeriodicGridDims(
        perpL, params.cutoff, metalGridCellCap(numAtoms));

    const pylimer_tools::utils::PeriodicStencilSpan stencilSpan =
      pylimer_tools::utils::computePeriodicStencilSpan(
        perpL, dims, params.cutoff);
    uint32_t fullAxisMask = 0u;
    std::array<int32_t, 3> halfSpanArr = { 1, 1, 1 };
    for (size_t d = 0; d < 3; ++d) {
      if (stencilSpan.fullAxis[d]) {
        fullAxisMask |= (1u << static_cast<uint32_t>(d));
        halfSpanArr[d] = 0;
      } else {
        halfSpanArr[d] = static_cast<int32_t>(stencilSpan.halfSpan[d]);
      }
    }

    MetalSimParams out = {};
    out.H = toSimdFloat3x3(box.getCellMatrix());
    out.Hinv = toSimdFloat3x3(box.getInverseCellMatrix());
    out.Hred = toSimdFloat3x3(box.getReducedCellMatrix());
    out.HredInv = toSimdFloat3x3(box.getReducedInverseCellMatrix());
    out.origin = toSimdFloat3(box.getOrigin());
    const Eigen::Array3d boxL = box.getL();
    out.boxL = toSimdFloat3(boxL.matrix());
    out.invBoxL = toSimdFloat3((1.0 / boxL).matrix());
    out.nCells = simd_make_uint3(static_cast<uint32_t>(dims[0]),
                                 static_cast<uint32_t>(dims[1]),
                                 static_cast<uint32_t>(dims[2]));
    out.halfSpan =
      simd_make_int3(halfSpanArr[0], halfSpanArr[1], halfSpanArr[2]);

    const std::array<Eigen::Vector3d, 13>& voronoiVecs =
      box.getVoronoiVectors();
    const std::array<double, 13>& voronoiHalfNormSq =
      box.getVoronoiHalfNormSq();
    for (size_t idx = 0; idx < 13; ++idx) {
      out.voronoiVecs[idx] =
        simd_make_float4(toSimdFloat3(voronoiVecs[idx]),
                         static_cast<float>(voronoiHalfNormSq[idx]));
    }
    out.safeInscribedRadiusSq =
      static_cast<float>(box.getSafeInscribedRadiusSq());
    out.fullAxisMask = fullAxisMask;
    out.numAtoms = numAtoms;
    out.totalCells = static_cast<uint32_t>(dims[0] * dims[1] * dims[2]);
    out.A = static_cast<float>(params.A);
    out.gamma = static_cast<float>(params.gamma);
    constexpr double kInv2Pow24 = 1.0 / 16777216.0;
    constexpr double kSqrt3 = 1.7320508075688772935274463415059;
    const double sigmaOverSqrtDt = params.sigma / std::sqrt(params.dt);
    out.randScale =
      static_cast<float>(sigmaOverSqrtDt * 2.0 * kSqrt3 * kInv2Pow24);
    out.randBias =
      static_cast<float>(sigmaOverSqrtDt * kSqrt3 * (kInv2Pow24 - 1.0));
    out.k = static_cast<float>(params.k);
    out.dt = static_cast<float>(params.dt);
    out.halfDt = static_cast<float>(0.5 * params.dt);
    out.lambdaDt = static_cast<float>(params.lambda * params.dt);
    out.cutoffSq = static_cast<float>(params.cutoff * params.cutoff);
    out.invCutoff = static_cast<float>(1.0 / params.cutoff);
    setRngStep(out, stepCounter);
    out.seed0 = seed0;
    out.seed1 = seed1;
    out.numSlipAtoms = numSlipAtoms;
    out.bondRestLength = static_cast<float>(params.bondRestLength);
    out.conservativeVirialOnly = params.conservativeVirialOnly ? 1u : 0u;
    out.numPairTypes = numPairTypes;
    return out;
  }

  inline MetalDeformParams buildDeformParams(
    const pylimer_tools::entities::Box& oldBox,
    const pylimer_tools::entities::Box& newBox,
    const uint32_t count)
  {
    const Eigen::Matrix3d F = oldBox.getDeformationGradientTo(newBox);
    MetalDeformParams out = {};
    out.F = toSimdFloat3x3(F);
    out.newH = toSimdFloat3x3(newBox.getCellMatrix());
    out.newHinv = toSimdFloat3x3(newBox.getInverseCellMatrix());
    out.oldOrigin = toSimdFloat3(oldBox.getOrigin());
    out.newOrigin = toSimdFloat3(newBox.getOrigin());
    out.count = count;
    return out;
  }

  inline Eigen::Matrix3d sumPartialStress(id<MTLBuffer> bufPartial,
                                          const uint32_t numTgs,
                                          const double volume)
  {
    const float* const ptr = static_cast<const float*>([bufPartial contents]);
    // xx, yy, zz, xy, xz, yz per threadgroup
    const Eigen::Vector<double, 6> sum =
      Eigen::Map<const Eigen::Matrix<float, 6, Eigen::Dynamic>>(
        ptr, 6, static_cast<Eigen::Index>(numTgs))
        .cast<double>()
        .rowwise()
        .sum();
    const double invV = 1.0 / volume;
    Eigen::Matrix3d m = Eigen::Matrix3d::Zero();
    m(0, 0) = sum[0] * invV;
    m(1, 1) = sum[1] * invV;
    m(2, 2) = sum[2] * invV;
    m(0, 1) = sum[3] * invV;
    m(1, 0) = sum[3] * invV;
    m(0, 2) = sum[4] * invV;
    m(2, 0) = sum[4] * invV;
    m(1, 2) = sum[5] * invV;
    m(2, 1) = sum[5] * invV;
    return m;
  }

  // ============================================================================
  // Process-Wide Metal Context Singleton
  // ============================================================================

  /** The function constants of the shaders; unused ones do not matter. */
  struct PipelineFlags
  {
    bool isOrthogonal = false;
    bool computeStress = false;
    bool hasNoise = false;
    bool assumeBoxLargeEnough = false;
    bool usePairTable = false;
    bool addSortedForces = false;
    bool clearInput = false;
  };

  class MetalDPDContext
  {
  public:
    static MetalDPDContext& instance()
    {
      static MetalDPDContext ctx;
      return ctx;
    }

    bool isAvailable() const { return this->available; }
    const std::string& getInitError() const { return this->initError; }
    id<MTLDevice> getDevice() const
    {
      return pylimer_tools::utils::MetalContext::instance().getDevice();
    }
    id<MTLCommandQueue> getQueue() const
    {
      return pylimer_tools::utils::MetalContext::instance().getQueue();
    }

    id<MTLComputePipelineState> getCountCellsPipe(const bool isOrthogonal) const
    {
      return this->pipesCountCells[isOrthogonal ? 1u : 0u];
    }
    id<MTLComputePipelineState> getScanBlocksPipe(const bool clearInput) const
    {
      return this->pipesScanBlocks[clearInput ? 1u : 0u];
    }
    id<MTLComputePipelineState> getScanAddBlockSumsPipe() const
    {
      return this->pipeScanAddBlockSums;
    }
    id<MTLComputePipelineState> getDeformPositionsPipe() const
    {
      return this->pipeDeformPositions;
    }
    id<MTLComputePipelineState> getDeformPositionsCountCellsPipe(
      const bool isOrthogonal) const
    {
      return this->pipesDeformPositionsCountCells[isOrthogonal ? 1u : 0u];
    }
    id<MTLComputePipelineState> getApplySortedForcesPipe() const
    {
      return this->pipeApplySortedForces;
    }

    static size_t pipeVariantIdx(const bool isOrthogonal,
                                 const bool computeStress,
                                 const bool thirdFlag)
    {
      return (isOrthogonal ? 4u : 0u) | (computeStress ? 2u : 0u) |
             (thirdFlag ? 1u : 0u);
    }

    static size_t pipeVariantIdx4(const bool b3,
                                  const bool b2,
                                  const bool b1,
                                  const bool b0)
    {
      return (b3 ? 8u : 0u) | (b2 ? 4u : 0u) | (b1 ? 2u : 0u) | (b0 ? 1u : 0u);
    }

    id<MTLComputePipelineState> getBondForcesPipe(
      const bool isOrthogonal,
      const bool computeStress,
      const bool assumeBoxLargeEnough) const
    {
      const size_t idx =
        pipeVariantIdx(isOrthogonal, computeStress, assumeBoxLargeEnough);
      return this->pipesBondForces[idx];
    }

    id<MTLComputePipelineState> getBondForcesAndScatterPipe(
      const bool isOrthogonal,
      const bool computeStress,
      const bool assumeBoxLargeEnough,
      const bool usePairTable) const
    {
      const size_t idx = pipeVariantIdx4(
        isOrthogonal, computeStress, assumeBoxLargeEnough, usePairTable);
      return this->pipesBondForcesAndScatter[idx];
    }

    id<MTLComputePipelineState> getSlipSpringForcesPipe(
      const bool isOrthogonal,
      const bool computeStress,
      const bool assumeBoxLargeEnough) const
    {
      const size_t idx =
        pipeVariantIdx(isOrthogonal, computeStress, assumeBoxLargeEnough);
      return this->pipesSlipSpringForces[idx];
    }

    id<MTLComputePipelineState> getPairForcesPipe(const bool isOrthogonal,
                                                  const bool computeStress,
                                                  const bool hasNoise,
                                                  const bool usePairTable) const
    {
      const size_t idx =
        pipeVariantIdx4(isOrthogonal, computeStress, hasNoise, usePairTable);
      return this->pipesPairForces[idx];
    }

    id<MTLComputePipelineState> getPairForcesHalfShellPipe(
      const bool isOrthogonal,
      const bool computeStress,
      const bool hasNoise,
      const bool usePairTable) const
    {
      const size_t idx =
        pipeVariantIdx4(isOrthogonal, computeStress, hasNoise, usePairTable);
      return this->pipesPairForcesHalfShell[idx];
    }

    id<MTLComputePipelineState> getVerletStep1Pipe(
      const bool isOrthogonal) const
    {
      return this->pipesVerletStep1[isOrthogonal ? 1u : 0u];
    }

    id<MTLComputePipelineState> getVerlet1CountCellsPipe(
      const bool isOrthogonal) const
    {
      return this->pipesVerlet1CountCells[isOrthogonal ? 1u : 0u];
    }

    id<MTLComputePipelineState> getVerlet2Verlet1CountCellsPipe(
      const bool isOrthogonal) const
    {
      return this->pipesVerlet2Verlet1CountCells[isOrthogonal ? 1u : 0u];
    }

    id<MTLComputePipelineState> getVerlet2Verlet1DeformCountCellsPipe(
      const bool isOrthogonal) const
    {
      return this->pipesVerlet2Verlet1DeformCountCells[isOrthogonal ? 1u : 0u];
    }

    id<MTLComputePipelineState> getVerletStep2Pipe(
      const bool computeStress,
      const bool addSortedForces) const
    {
      const size_t idx =
        (computeStress ? 2u : 0u) | (addSortedForces ? 1u : 0u);
      return this->pipesVerletStep2[idx];
    }

  private:
    MetalDPDContext()
    {
      @autoreleasepool {
        const pylimer_tools::utils::MetalContext& sharedCtx =
          pylimer_tools::utils::MetalContext::instance();
        if (!sharedCtx.isAvailable()) {
          this->initError = sharedCtx.getInitError();
          return;
        }
        id<MTLDevice> device = sharedCtx.getDevice();

        NSError* error = nil;
        NSString* source = [NSString stringWithUTF8String:kMetalDPDShaders];
        MTLCompileOptions* compileOpts = nil;
        if (@available(macOS 13.0, *)) {
          compileOpts = [[MTLCompileOptions alloc] init];
          compileOpts.languageVersion = MTLLanguageVersion3_0;
        }
        id<MTLLibrary> library = [device newLibraryWithSource:source
                                                      options:compileOpts
                                                        error:&error];
        if (!library) {
          const char* desc =
            error ? [[error localizedDescription] UTF8String] : "unknown error";
          this->initError =
            std::string("Failed to compile Metal DPD shaders: ") + desc;
          std::cerr << this->initError << std::endl;
          return;
        }

        const auto makeBasicPipe =
          [&](NSString* name) -> id<MTLComputePipelineState> {
          const id<MTLComputePipelineState> pipe =
            utils::makeComputePipeline(device, library, name);
          if (!pipe) {
            this->initError =
              std::string("Failed to build pipeline for ") + [name UTF8String];
          }
          return pipe;
        };

        auto makeSpecializedPipe =
          [&](NSString* name,
              const PipelineFlags& flags) -> id<MTLComputePipelineState> {
          // in the order of the function_constant indices of the shaders
          const std::array<bool, 7> values = {
            flags.isOrthogonal, flags.computeStress,
            flags.hasNoise,     flags.assumeBoxLargeEnough,
            flags.usePairTable, flags.addSortedForces,
            flags.clearInput
          };
          MTLFunctionConstantValues* constants =
            [[MTLFunctionConstantValues alloc] init];
          for (size_t c = 0; c < values.size(); ++c) {
            [constants setConstantValue:&values[c]
                                   type:MTLDataTypeBool
                                atIndex:c];
          }
          NSError* fnErr = nil;
          id<MTLFunction> fn = [library newFunctionWithName:name
                                             constantValues:constants
                                                      error:&fnErr];
          if (!fn) {
            const char* desc = fnErr ? [[fnErr localizedDescription] UTF8String]
                                     : "unknown error";
            this->initError =
              std::string("Failed to specialize Metal function ") +
              [name UTF8String] + ": " + desc;
            return nil;
          }
          NSError* pipeErr = nil;
          id<MTLComputePipelineState> pipe =
            [device newComputePipelineStateWithFunction:fn error:&pipeErr];
          if (!pipe) {
            const char* desc = pipeErr
                                 ? [[pipeErr localizedDescription] UTF8String]
                                 : "unknown error";
            this->initError = std::string("Failed to build pipeline for ") +
                              [name UTF8String] + ": " + desc;
          }
          return pipe;
        };

        this->pipeScanAddBlockSums = makeBasicPipe(@"dpd_scan_add_block_sums");
        this->pipeDeformPositions = makeBasicPipe(@"dpd_deform_positions");
        this->pipeApplySortedForces = makeBasicPipe(@"dpd_apply_sorted_forces");

        if (!this->pipeScanAddBlockSums || !this->pipeDeformPositions ||
            !this->pipeApplySortedForces) {
          std::cerr << this->initError << std::endl;
          return;
        }

        for (size_t idx = 0; idx < 2; ++idx) {
          const bool flag = (idx != 0);
          const PipelineFlags orthoFlags = { .isOrthogonal = flag };
          this->pipesCountCells[idx] =
            makeSpecializedPipe(@"dpd_count_cells", orthoFlags);
          this->pipesScanBlocks[idx] =
            makeSpecializedPipe(@"dpd_scan_blocks", { .clearInput = flag });
          this->pipesDeformPositionsCountCells[idx] = makeSpecializedPipe(
            @"dpd_deform_positions_count_cells", orthoFlags);
          this->pipesVerletStep1[idx] =
            makeSpecializedPipe(@"dpd_verlet_step1", orthoFlags);
          this->pipesVerlet1CountCells[idx] =
            makeSpecializedPipe(@"dpd_verlet1_count_cells", orthoFlags);
          this->pipesVerlet2Verlet1CountCells[idx] =
            makeSpecializedPipe(@"dpd_verlet2_verlet1_count_cells", orthoFlags);
          this->pipesVerlet2Verlet1DeformCountCells[idx] = makeSpecializedPipe(
            @"dpd_verlet2_verlet1_deform_count_cells", orthoFlags);
          if (!this->pipesCountCells[idx] || !this->pipesScanBlocks[idx] ||
              !this->pipesDeformPositionsCountCells[idx] ||
              !this->pipesVerletStep1[idx] ||
              !this->pipesVerlet1CountCells[idx] ||
              !this->pipesVerlet2Verlet1CountCells[idx] ||
              !this->pipesVerlet2Verlet1DeformCountCells[idx]) {
            std::cerr << this->initError << std::endl;
            return;
          }
        }

        for (size_t idx = 0; idx < 4; ++idx) {
          this->pipesVerletStep2[idx] =
            makeSpecializedPipe(@"dpd_verlet_step2",
                                { .computeStress = (idx & 2u) != 0,
                                  .addSortedForces = (idx & 1u) != 0 });
          if (!this->pipesVerletStep2[idx]) {
            std::cerr << this->initError << std::endl;
            return;
          }
        }

        for (size_t idx = 0; idx < 8; ++idx) {
          const PipelineFlags flags = { .isOrthogonal = (idx & 4u) != 0,
                                        .computeStress = (idx & 2u) != 0,
                                        .assumeBoxLargeEnough =
                                          (idx & 1u) != 0 };
          this->pipesBondForces[idx] =
            makeSpecializedPipe(@"dpd_bond_forces", flags);
          this->pipesSlipSpringForces[idx] =
            makeSpecializedPipe(@"dpd_slipspring_forces", flags);
          if (!this->pipesBondForces[idx] ||
              !this->pipesSlipSpringForces[idx]) {
            std::cerr << this->initError << std::endl;
            return;
          }
        }

        for (size_t idx = 0; idx < 16; ++idx) {
          const PipelineFlags bondFlags = { .isOrthogonal = (idx & 8u) != 0,
                                            .computeStress = (idx & 4u) != 0,
                                            .assumeBoxLargeEnough =
                                              (idx & 2u) != 0,
                                            .usePairTable = (idx & 1u) != 0 };
          const PipelineFlags pairFlags = { .isOrthogonal = (idx & 8u) != 0,
                                            .computeStress = (idx & 4u) != 0,
                                            .hasNoise = (idx & 2u) != 0,
                                            .usePairTable = (idx & 1u) != 0 };
          this->pipesBondForcesAndScatter[idx] =
            makeSpecializedPipe(@"dpd_bond_forces_and_scatter", bondFlags);
          this->pipesPairForces[idx] =
            makeSpecializedPipe(@"dpd_pair_forces", pairFlags);
          this->pipesPairForcesHalfShell[idx] =
            makeSpecializedPipe(@"dpd_pair_forces_halfshell", pairFlags);
          if (!this->pipesBondForcesAndScatter[idx] ||
              !this->pipesPairForces[idx] ||
              !this->pipesPairForcesHalfShell[idx]) {
            std::cerr << this->initError << std::endl;
            return;
          }
        }

        this->available = true;
      }
    }

    bool available = false;
    std::string initError;

    id<MTLComputePipelineState> pipeScanAddBlockSums = nil;
    id<MTLComputePipelineState> pipeDeformPositions = nil;
    id<MTLComputePipelineState> pipeApplySortedForces = nil;
    std::array<id<MTLComputePipelineState>, 2> pipesCountCells{};
    std::array<id<MTLComputePipelineState>, 2> pipesScanBlocks{};
    std::array<id<MTLComputePipelineState>, 2> pipesDeformPositionsCountCells{};
    std::array<id<MTLComputePipelineState>, 2> pipesVerletStep1{};
    std::array<id<MTLComputePipelineState>, 2> pipesVerlet1CountCells{};
    std::array<id<MTLComputePipelineState>, 2> pipesVerlet2Verlet1CountCells{};
    std::array<id<MTLComputePipelineState>, 2>
      pipesVerlet2Verlet1DeformCountCells{};
    std::array<id<MTLComputePipelineState>, 4> pipesVerletStep2{};
    std::array<id<MTLComputePipelineState>, 8> pipesBondForces{};
    std::array<id<MTLComputePipelineState>, 8> pipesSlipSpringForces{};
    std::array<id<MTLComputePipelineState>, 16> pipesBondForcesAndScatter{};
    std::array<id<MTLComputePipelineState>, 16> pipesPairForces{};
    std::array<id<MTLComputePipelineState>, 16> pipesPairForcesHalfShell{};
  };

} // namespace

bool
isMetalDPDAvailable()
{
  return MetalDPDContext::instance().isAvailable();
}

// ============================================================================
// MetalDPDBackend::Impl
// ============================================================================

struct MetalDPDBackend::Impl
{
  pylimer_tools::entities::Box currentBox;

  uint32_t numAtoms = 0;
  uint32_t topologyNumAtoms = 0;
  uint32_t numSlipAtoms = 0;

  uint32_t seed0 = 0x12345678u;
  uint32_t seed1 = 0x9ABCDEF0u;
  uint64_t stepCounter = 0;

  MetalDPDProfileTimings profileTimings;

  // Per-atom state buffers
  id<MTLBuffer> bufWrappedPos = nil;
  id<MTLBuffer> bufImageFlags = nil;
  id<MTLBuffer> bufVel = nil;
  id<MTLBuffer> bufVelPlus = nil;
  id<MTLBuffer> bufForces = nil;
  id<MTLBuffer> bufAtomBondOffsets = nil;
  size_t capAtoms = 0;

  // Sorted pair-force scratch buffers (GPU-only private storage)
  id<MTLBuffer> bufAtomFlatCell = nil;
  id<MTLBuffer> bufAtomLocalSlot = nil;
  id<MTLBuffer> bufAtomSortedIdx = nil;
  id<MTLBuffer> bufSortedPos = nil;
  id<MTLBuffer> bufSortedVel = nil;
  id<MTLBuffer> bufSortedForces = nil;
  size_t capSortedAtoms = 0;

  // CSR bond adjacency buffers
  id<MTLBuffer> bufBondAdjPartner = nil;
  id<MTLBuffer> bufBondAdjImage = nil;
  size_t capBondAdj = 0;

  // Compacted slip-spring CSR buffers
  id<MTLBuffer> bufSlipAtomIdx = nil;
  id<MTLBuffer> bufSlipAtomOffsets = nil;
  size_t capSlipAtoms = 0;
  id<MTLBuffer> bufSlipAdjPartner = nil;
  id<MTLBuffer> bufSlipAdjImage = nil;
  size_t capSlipAdj = 0;
  id<MTLBuffer> bufPartialStressSlip = nil;
  size_t capPartialSlipTgs = 0;

  // Per-type pair repulsion (a 1-element dummy while disabled)
  id<MTLBuffer> bufAtomTypeIdx = nil;
  id<MTLBuffer> bufPairATable = nil;
  uint32_t numPairTypes = 0;

  void ensurePairRepulsionBuffers()
  {
    if (!this->bufAtomTypeIdx) {
      id<MTLDevice> device = MetalDPDContext::instance().getDevice();
      this->bufAtomTypeIdx = utils::makeSharedBuffer(device, sizeof(uint32_t));
      this->bufPairATable = utils::makeSharedBuffer(device, sizeof(float));
    }
  }

  // Cell list + scan buffers (GPU-only private storage)
  id<MTLBuffer> bufCellCounts = nil;
  id<MTLBuffer> bufCellOffsets = nil;
  size_t capCells = 0;
  bool needsCellCountsZero = true;

  id<MTLBuffer> bufBlockSums1 = nil;
  id<MTLBuffer> bufBlockSums1Scanned = nil;
  size_t capBlockSums1 = 0;

  id<MTLBuffer> bufBlockSums2 = nil;
  id<MTLBuffer> bufBlockSums2Scanned = nil;
  size_t capBlockSums2 = 0;

  id<MTLBuffer> bufBlockSumsDummy = nil;

  // Threadgroup stress partial buffers (6 floats per threadgroup)
  id<MTLBuffer> bufPartialStressBond = nil;
  id<MTLBuffer> bufPartialStressPair = nil;
  id<MTLBuffer> bufPartialStressKin = nil;
  size_t capPartialTgs = 0;
  size_t capPartialPairTgs = 0;

  void ensureAtomBuffers(const size_t nAtoms)
  {
    const size_t reqAtoms = std::max<size_t>(1, nAtoms);
    id<MTLDevice> device = MetalDPDContext::instance().getDevice();
    if (!this->bufWrappedPos || this->capAtoms < reqAtoms) {
      const size_t newCap = growCapacity(reqAtoms, this->capAtoms);
      this->bufWrappedPos =
        utils::makeSharedBuffer(device, newCap * sizeof(simd_float4));
      this->bufImageFlags =
        utils::makeSharedBuffer(device, newCap * sizeof(simd_int4));
      this->bufVel =
        utils::makeSharedBuffer(device, newCap * sizeof(simd_float4));
      this->bufVelPlus =
        utils::makeSharedBuffer(device, newCap * sizeof(simd_float4));
      this->bufForces =
        utils::makeSharedBuffer(device, newCap * sizeof(simd_float4));
      this->bufAtomBondOffsets =
        utils::makeSharedBuffer(device, (newCap + 1) * sizeof(uint32_t));
      std::memset([this->bufAtomBondOffsets contents],
                  0,
                  (newCap + 1) * sizeof(uint32_t));
      this->capAtoms = newCap;
    }

    if (!this->bufBondAdjPartner) {
      this->capBondAdj = 16;
      this->bufBondAdjPartner =
        utils::makeSharedBuffer(device, this->capBondAdj * sizeof(uint32_t));
      this->bufBondAdjImage =
        utils::makeSharedBuffer(device, this->capBondAdj * sizeof(simd_int4));
    }

    this->ensurePairRepulsionBuffers();

    const size_t numTgs =
      std::max<size_t>(1, (reqAtoms + kThreadgroupSize - 1) / kThreadgroupSize);
    if (!this->bufPartialStressBond || this->capPartialTgs < numTgs) {
      const size_t newCap = growCapacity(numTgs, this->capPartialTgs);
      this->bufPartialStressBond =
        utils::makeSharedBuffer(device, newCap * 6 * sizeof(float));
      this->bufPartialStressKin =
        utils::makeSharedBuffer(device, newCap * 6 * sizeof(float));
      this->capPartialTgs = newCap;
    }

    const size_t numPairTgs =
      pairThreadgroupCount(static_cast<uint32_t>(reqAtoms));
    if (!this->bufPartialStressPair || this->capPartialPairTgs < numPairTgs) {
      const size_t newCap = growCapacity(numPairTgs, this->capPartialPairTgs);
      this->bufPartialStressPair =
        utils::makeSharedBuffer(device, newCap * 6 * sizeof(float));
      this->capPartialPairTgs = newCap;
    }
  }

  void ensureBondAdjBuffers(const size_t nEntries)
  {
    const size_t req = std::max<size_t>(16, nEntries);
    if (!this->bufBondAdjPartner || this->capBondAdj < req) {
      id<MTLDevice> device = MetalDPDContext::instance().getDevice();
      const size_t newCap = growCapacity(req, this->capBondAdj);
      this->bufBondAdjPartner =
        utils::makeSharedBuffer(device, newCap * sizeof(uint32_t));
      this->bufBondAdjImage =
        utils::makeSharedBuffer(device, newCap * sizeof(simd_int4));
      this->capBondAdj = newCap;
    }
  }

  void ensureSlipSpringBuffers(const size_t nSlipAtoms, const size_t nEntries)
  {
    id<MTLDevice> device = MetalDPDContext::instance().getDevice();
    const size_t reqAtoms = std::max<size_t>(1, nSlipAtoms);
    if (!this->bufSlipAtomIdx || this->capSlipAtoms < reqAtoms) {
      const size_t newCap = growCapacity(reqAtoms, this->capSlipAtoms);
      this->bufSlipAtomIdx =
        utils::makeSharedBuffer(device, newCap * sizeof(uint32_t));
      this->bufSlipAtomOffsets =
        utils::makeSharedBuffer(device, (newCap + 1) * sizeof(uint32_t));
      this->capSlipAtoms = newCap;
    }

    const size_t reqEntries = std::max<size_t>(16, nEntries);
    if (!this->bufSlipAdjPartner || this->capSlipAdj < reqEntries) {
      const size_t newCap = growCapacity(reqEntries, this->capSlipAdj);
      this->bufSlipAdjPartner =
        utils::makeSharedBuffer(device, newCap * sizeof(uint32_t));
      this->bufSlipAdjImage =
        utils::makeSharedBuffer(device, newCap * sizeof(simd_int4));
      this->capSlipAdj = newCap;
    }

    const size_t numSlipTgs =
      std::max<size_t>(1, (reqAtoms + kThreadgroupSize - 1) / kThreadgroupSize);
    if (!this->bufPartialStressSlip || this->capPartialSlipTgs < numSlipTgs) {
      const size_t newCap = growCapacity(numSlipTgs, this->capPartialSlipTgs);
      this->bufPartialStressSlip =
        utils::makeSharedBuffer(device, newCap * 6 * sizeof(float));
      this->capPartialSlipTgs = newCap;
    }
  }

  void ensureCellAndSortBuffers(const size_t nAtoms, const size_t totalCells)
  {
    id<MTLDevice> device = MetalDPDContext::instance().getDevice();
    const size_t reqAtoms = std::max<size_t>(1, nAtoms);
    if (!this->bufAtomFlatCell || this->capSortedAtoms < reqAtoms) {
      const size_t newCap = growCapacity(reqAtoms, this->capSortedAtoms);
      this->bufAtomFlatCell =
        utils::makePrivateBuffer(device, newCap * sizeof(uint32_t));
      this->bufAtomLocalSlot =
        utils::makePrivateBuffer(device, newCap * sizeof(uint32_t));
      this->bufAtomSortedIdx =
        utils::makePrivateBuffer(device, newCap * sizeof(uint32_t));
      this->bufSortedPos =
        utils::makePrivateBuffer(device, newCap * sizeof(simd_float4));
      this->bufSortedVel =
        utils::makePrivateBuffer(device, newCap * sizeof(simd_float4));
      this->bufSortedForces =
        utils::makePrivateBuffer(device, newCap * 3 * sizeof(float));
      this->capSortedAtoms = newCap;
    }

    const size_t nScan = std::max<size_t>(2, totalCells + 1);
    if (!this->bufCellCounts || this->capCells < nScan) {
      const size_t newCap = growCapacity(nScan, this->capCells);
      this->bufCellCounts =
        utils::makePrivateBuffer(device, newCap * sizeof(uint32_t));
      this->bufCellOffsets =
        utils::makePrivateBuffer(device, newCap * sizeof(uint32_t));
      this->capCells = newCap;
      this->needsCellCountsZero = true;
    }

    const size_t reqB1 = std::max<size_t>(
      1, (nScan + kScanElemsPerBlock - 1) / kScanElemsPerBlock);
    if (!this->bufBlockSums1 || this->capBlockSums1 < reqB1) {
      const size_t newCap = growCapacity(reqB1, this->capBlockSums1);
      this->bufBlockSums1 =
        utils::makePrivateBuffer(device, newCap * sizeof(uint32_t));
      this->bufBlockSums1Scanned =
        utils::makePrivateBuffer(device, newCap * sizeof(uint32_t));
      this->capBlockSums1 = newCap;
    }

    const size_t reqB2 = std::max<size_t>(
      1, (reqB1 + kScanElemsPerBlock - 1) / kScanElemsPerBlock);
    if (!this->bufBlockSums2 || this->capBlockSums2 < reqB2) {
      const size_t newCap = growCapacity(reqB2, this->capBlockSums2);
      this->bufBlockSums2 =
        utils::makePrivateBuffer(device, newCap * sizeof(uint32_t));
      this->bufBlockSums2Scanned =
        utils::makePrivateBuffer(device, newCap * sizeof(uint32_t));
      this->capBlockSums2 = newCap;
    }

    if (!this->bufBlockSumsDummy) {
      this->bufBlockSumsDummy =
        utils::makePrivateBuffer(device, 4 * sizeof(uint32_t));
    }
  }

  void encodeZeroCellCountsIfNeeded(id<MTLCommandBuffer> cmd)
  {
    if (!this->needsCellCountsZero || !this->bufCellCounts) {
      return;
    }
    id<MTLBlitCommandEncoder> blit = [cmd blitCommandEncoder];
    [blit fillBuffer:this->bufCellCounts
               range:NSMakeRange(0, this->capCells * sizeof(uint32_t))
               value:0];
    [blit endEncoding];
    this->needsCellCountsZero = false;
  }

  void encodeCountCells(id<MTLComputeCommandEncoder> enc,
                        const MetalSimParams& simParams,
                        const bool isOrthogonal)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const uint32_t nAtoms = simParams.numAtoms;
    [enc setComputePipelineState:ctx.getCountCellsPipe(isOrthogonal)];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufCellCounts offset:0 atIndex:1];
    [enc setBuffer:this->bufAtomFlatCell offset:0 atIndex:2];
    [enc setBuffer:this->bufAtomLocalSlot offset:0 atIndex:3];
    [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:4];
    [enc dispatchThreads:MTLSizeMake(nAtoms, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(nAtoms, kThreadgroupSize), 1, 1)];
  }

  void encodePrefixSum(id<MTLComputeCommandEncoder> enc, const uint32_t nScan)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    id<MTLComputePipelineState> pipeScanClear = ctx.getScanBlocksPipe(true);
    id<MTLComputePipelineState> pipeScanKeep = ctx.getScanBlocksPipe(false);
    id<MTLComputePipelineState> pipeAdd = ctx.getScanAddBlockSumsPipe();

    const uint32_t numBlocks1 =
      (nScan + kScanElemsPerBlock - 1u) / kScanElemsPerBlock;

    [enc setComputePipelineState:pipeScanClear];
    [enc setBuffer:this->bufCellCounts offset:0 atIndex:0];
    [enc setBuffer:this->bufCellOffsets offset:0 atIndex:1];
    [enc setBuffer:this->bufBlockSums1 offset:0 atIndex:2];
    [enc setBytes:&nScan length:sizeof(uint32_t) atIndex:3];
    [enc dispatchThreadgroups:MTLSizeMake(numBlocks1, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];

    if (numBlocks1 <= 1u) {
      return;
    }

    const uint32_t numBlocks2 =
      (numBlocks1 + kScanElemsPerBlock - 1u) / kScanElemsPerBlock;

    [enc setComputePipelineState:pipeScanKeep];
    [enc setBuffer:this->bufBlockSums1 offset:0 atIndex:0];
    [enc setBuffer:this->bufBlockSums1Scanned offset:0 atIndex:1];
    [enc setBuffer:this->bufBlockSums2 offset:0 atIndex:2];
    [enc setBytes:&numBlocks1 length:sizeof(uint32_t) atIndex:3];
    [enc dispatchThreadgroups:MTLSizeMake(numBlocks2, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];

    if (numBlocks2 > 1u) {
      RUNTIME_EXP_IFN(
        numBlocks2 <= kScanElemsPerBlock,
        "Cell grid exceeds 3-level prefix sum capacity (2^30 - 1 cells).");
      [enc setComputePipelineState:pipeScanKeep];
      [enc setBuffer:this->bufBlockSums2 offset:0 atIndex:0];
      [enc setBuffer:this->bufBlockSums2Scanned offset:0 atIndex:1];
      [enc setBuffer:this->bufBlockSumsDummy offset:0 atIndex:2];
      [enc setBytes:&numBlocks2 length:sizeof(uint32_t) atIndex:3];
      [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];

      [enc setComputePipelineState:pipeAdd];
      [enc setBuffer:this->bufBlockSums1Scanned offset:0 atIndex:0];
      [enc setBuffer:this->bufBlockSums2Scanned offset:0 atIndex:1];
      [enc setBytes:&numBlocks1 length:sizeof(uint32_t) atIndex:2];
      [enc dispatchThreadgroups:MTLSizeMake(numBlocks2, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
    }

    [enc setComputePipelineState:pipeAdd];
    [enc setBuffer:this->bufCellOffsets offset:0 atIndex:0];
    [enc setBuffer:this->bufBlockSums1Scanned offset:0 atIndex:1];
    [enc setBytes:&nScan length:sizeof(uint32_t) atIndex:2];
    [enc dispatchThreadgroups:MTLSizeMake(numBlocks1, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
  }

  void encodeSlipSpringForces(id<MTLComputeCommandEncoder> enc,
                              const MetalSimParams& simParams,
                              const bool isOrthogonal,
                              const bool assumeBoxLargeEnough,
                              const bool computeStress)
  {
    if (this->numSlipAtoms == 0u) {
      return;
    }
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const uint32_t numSlipTgs =
      (this->numSlipAtoms + kThreadgroupSize - 1u) / kThreadgroupSize;
    [enc setComputePipelineState:ctx.getSlipSpringForcesPipe(
                                   isOrthogonal,
                                   computeStress,
                                   assumeBoxLargeEnough)];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufImageFlags offset:0 atIndex:1];
    [enc setBuffer:this->bufSlipAtomIdx offset:0 atIndex:2];
    [enc setBuffer:this->bufSlipAtomOffsets offset:0 atIndex:3];
    [enc setBuffer:this->bufSlipAdjPartner offset:0 atIndex:4];
    [enc setBuffer:this->bufSlipAdjImage offset:0 atIndex:5];
    [enc setBuffer:this->bufForces offset:0 atIndex:6];
    [enc setBuffer:this->bufPartialStressSlip offset:0 atIndex:7];
    [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:8];
    [enc dispatchThreadgroups:MTLSizeMake(numSlipTgs, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
  }

  /** Adds the bonded forces to `bufForces`; the pair forces (of more than one
   * atom) are left in `bufSortedForces`. */
  void encodeForceEvaluationFromCountedCells(id<MTLComputeCommandEncoder> enc,
                                             const MetalSimParams& simParams,
                                             const bool isOrthogonal,
                                             const bool assumeBoxLargeEnough,
                                             const bool computeStress,
                                             const bool hasNoise)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const uint32_t nAtoms = simParams.numAtoms;
    const uint32_t numTgs = atomThreadgroupCount(nAtoms);
    const bool usePairTable = (simParams.numPairTypes > 0u);

    if (nAtoms <= 1u) {
      [enc setComputePipelineState:ctx.getBondForcesPipe(isOrthogonal,
                                                         computeStress,
                                                         assumeBoxLargeEnough)];
      [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
      [enc setBuffer:this->bufImageFlags offset:0 atIndex:1];
      [enc setBuffer:this->bufAtomBondOffsets offset:0 atIndex:2];
      [enc setBuffer:this->bufBondAdjPartner offset:0 atIndex:3];
      [enc setBuffer:this->bufBondAdjImage offset:0 atIndex:4];
      [enc setBuffer:this->bufForces offset:0 atIndex:5];
      [enc setBuffer:this->bufPartialStressBond offset:0 atIndex:6];
      [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:7];
      [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];

      this->encodeSlipSpringForces(
        enc, simParams, isOrthogonal, assumeBoxLargeEnough, computeStress);
      return;
    }

    // 1. Prefix sum on pre-counted cellCounts -> cellOffsets (also clears
    // cellCounts in place via kClearInput = true)
    this->encodePrefixSum(enc, simParams.totalCells + 1u);

    // 2. Fused bond forces + spatial scatter + zero sortedForces
    [enc setComputePipelineState:ctx.getBondForcesAndScatterPipe(
                                   isOrthogonal,
                                   computeStress,
                                   assumeBoxLargeEnough,
                                   usePairTable)];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufImageFlags offset:0 atIndex:1];
    [enc setBuffer:this->bufAtomBondOffsets offset:0 atIndex:2];
    [enc setBuffer:this->bufBondAdjPartner offset:0 atIndex:3];
    [enc setBuffer:this->bufBondAdjImage offset:0 atIndex:4];
    [enc setBuffer:this->bufForces offset:0 atIndex:5];
    [enc setBuffer:this->bufPartialStressBond offset:0 atIndex:6];
    [enc setBuffer:this->bufCellOffsets offset:0 atIndex:7];
    [enc setBuffer:this->bufAtomFlatCell offset:0 atIndex:8];
    [enc setBuffer:this->bufAtomLocalSlot offset:0 atIndex:9];
    [enc setBuffer:this->bufVel offset:0 atIndex:10];
    [enc setBuffer:this->bufSortedPos offset:0 atIndex:11];
    [enc setBuffer:this->bufSortedVel offset:0 atIndex:12];
    [enc setBuffer:this->bufAtomSortedIdx offset:0 atIndex:13];
    [enc setBuffer:this->bufSortedForces offset:0 atIndex:14];
    [enc setBuffer:this->bufAtomTypeIdx offset:0 atIndex:15];
    [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:16];
    [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];

    // 2b. Compacted slip-spring forces (if any active slip-springs)
    this->encodeSlipSpringForces(
      enc, simParams, isOrthogonal, assumeBoxLargeEnough, computeStress);

    // 3. Pair forces (half-shell atomic Newton's 3rd law, or full-neighbor
    // fallback for tiny / heavily sheared boxes)
    const bool useHalfShell = canUseHalfShell(simParams);
    [enc
      setComputePipelineState:useHalfShell
                                ? ctx.getPairForcesHalfShellPipe(isOrthogonal,
                                                                 computeStress,
                                                                 hasNoise,
                                                                 usePairTable)
                                : ctx.getPairForcesPipe(isOrthogonal,
                                                        computeStress,
                                                        hasNoise,
                                                        usePairTable)];
    [enc setBuffer:this->bufSortedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufSortedVel offset:0 atIndex:1];
    [enc setBuffer:this->bufCellOffsets offset:0 atIndex:2];
    [enc setBuffer:this->bufSortedForces offset:0 atIndex:3];
    [enc setBuffer:this->bufPartialStressPair offset:0 atIndex:4];
    [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:5];
    [enc setBuffer:this->bufPairATable offset:0 atIndex:6];
    [enc dispatchThreadgroups:MTLSizeMake(pairThreadgroupCount(nAtoms), 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kPairThreadgroupSize, 1, 1)];
  }

  void encodeApplySortedForces(id<MTLComputeCommandEncoder> enc,
                               const uint32_t nAtoms)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    [enc setComputePipelineState:ctx.getApplySortedForcesPipe()];
    [enc setBuffer:this->bufForces offset:0 atIndex:0];
    [enc setBuffer:this->bufSortedForces offset:0 atIndex:1];
    [enc setBuffer:this->bufAtomSortedIdx offset:0 atIndex:2];
    [enc setBytes:&nAtoms length:sizeof(uint32_t) atIndex:3];
    [enc dispatchThreads:MTLSizeMake(nAtoms, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(nAtoms, kThreadgroupSize), 1, 1)];
  }

  void encodeVerletStep1(id<MTLComputeCommandEncoder> enc,
                         const MetalSimParams& simParams,
                         const bool isOrthogonal)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const uint32_t nAtoms = simParams.numAtoms;
    [enc setComputePipelineState:ctx.getVerletStep1Pipe(isOrthogonal)];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufImageFlags offset:0 atIndex:1];
    [enc setBuffer:this->bufVel offset:0 atIndex:2];
    [enc setBuffer:this->bufVelPlus offset:0 atIndex:3];
    [enc setBuffer:this->bufForces offset:0 atIndex:4];
    [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:5];
    [enc dispatchThreads:MTLSizeMake(nAtoms, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(nAtoms, kThreadgroupSize), 1, 1)];
  }

  /** Encode verlet step 1 + cell counting, optionally fused with the
   * previous step's verlet step 2 including its pair forces. */
  void encodeVerlet1CountCells(id<MTLComputeCommandEncoder> enc,
                               const MetalSimParams& simParams,
                               const bool isOrthogonal,
                               const bool fusePreviousVerlet2)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const uint32_t nAtoms = simParams.numAtoms;
    [enc
      setComputePipelineState:fusePreviousVerlet2
                                ? ctx.getVerlet2Verlet1CountCellsPipe(
                                    isOrthogonal)
                                : ctx.getVerlet1CountCellsPipe(isOrthogonal)];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufImageFlags offset:0 atIndex:1];
    [enc setBuffer:this->bufVel offset:0 atIndex:2];
    [enc setBuffer:this->bufVelPlus offset:0 atIndex:3];
    [enc setBuffer:this->bufForces offset:0 atIndex:4];
    [enc setBuffer:this->bufCellCounts offset:0 atIndex:5];
    [enc setBuffer:this->bufAtomFlatCell offset:0 atIndex:6];
    [enc setBuffer:this->bufAtomLocalSlot offset:0 atIndex:7];
    if (fusePreviousVerlet2) {
      [enc setBuffer:this->bufSortedForces offset:0 atIndex:8];
      [enc setBuffer:this->bufAtomSortedIdx offset:0 atIndex:9];
      [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:10];
    } else {
      [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:8];
    }
    [enc dispatchThreads:MTLSizeMake(nAtoms, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(nAtoms, kThreadgroupSize), 1, 1)];
  }

  void encodeVerletStep2(id<MTLComputeCommandEncoder> enc,
                         const MetalSimParams& simParams,
                         const bool computeStress,
                         const bool addSortedForces)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const uint32_t nAtoms = simParams.numAtoms;
    const uint32_t numTgs = atomThreadgroupCount(nAtoms);
    [enc setComputePipelineState:ctx.getVerletStep2Pipe(computeStress,
                                                        addSortedForces)];
    [enc setBuffer:this->bufVel offset:0 atIndex:0];
    [enc setBuffer:this->bufVelPlus offset:0 atIndex:1];
    [enc setBuffer:this->bufForces offset:0 atIndex:2];
    [enc setBuffer:this->bufPartialStressKin offset:0 atIndex:3];
    // not allocated, but not used either, without pair forces
    [enc setBuffer:this->bufSortedForces offset:0 atIndex:4];
    [enc setBuffer:this->bufAtomSortedIdx offset:0 atIndex:5];
    [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:6];
    [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
  }

  void encodeDeformPositions(id<MTLComputeCommandEncoder> enc,
                             const pylimer_tools::entities::Box& oldBox,
                             const pylimer_tools::entities::Box& newBox)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const MetalDeformParams posParams =
      buildDeformParams(oldBox, newBox, this->numAtoms);
    [enc setComputePipelineState:ctx.getDeformPositionsPipe()];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufImageFlags offset:0 atIndex:1];
    [enc setBytes:&posParams length:sizeof(MetalDeformParams) atIndex:2];
    [enc dispatchThreads:MTLSizeMake(this->numAtoms, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(this->numAtoms, kThreadgroupSize),
                              1,
                              1)];
  }

  void encodeDeformPositionsCountCells(
    id<MTLComputeCommandEncoder> enc,
    const pylimer_tools::entities::Box& oldBox,
    const pylimer_tools::entities::Box& newBox,
    const MetalSimParams& nextSimParams,
    const bool newOrtho)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const MetalDeformParams posParams =
      buildDeformParams(oldBox, newBox, this->numAtoms);
    [enc
      setComputePipelineState:ctx.getDeformPositionsCountCellsPipe(newOrtho)];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufImageFlags offset:0 atIndex:1];
    [enc setBuffer:this->bufCellCounts offset:0 atIndex:2];
    [enc setBuffer:this->bufAtomFlatCell offset:0 atIndex:3];
    [enc setBuffer:this->bufAtomLocalSlot offset:0 atIndex:4];
    [enc setBytes:&posParams length:sizeof(MetalDeformParams) atIndex:5];
    [enc setBytes:&nextSimParams length:sizeof(MetalSimParams) atIndex:6];
    [enc dispatchThreads:MTLSizeMake(this->numAtoms, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(this->numAtoms, kThreadgroupSize),
                              1,
                              1)];
  }

  void encodeVerlet2Verlet1DeformCountCells(
    id<MTLComputeCommandEncoder> enc,
    const MetalSimParams& prevSimParams,
    const pylimer_tools::entities::Box& oldBox,
    const pylimer_tools::entities::Box& newBox,
    const MetalSimParams& nextSimParams,
    const bool bothOrthogonal)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const MetalDeformParams posParams =
      buildDeformParams(oldBox, newBox, this->numAtoms);
    [enc setComputePipelineState:ctx.getVerlet2Verlet1DeformCountCellsPipe(
                                   bothOrthogonal)];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufImageFlags offset:0 atIndex:1];
    [enc setBuffer:this->bufVel offset:0 atIndex:2];
    [enc setBuffer:this->bufVelPlus offset:0 atIndex:3];
    [enc setBuffer:this->bufForces offset:0 atIndex:4];
    [enc setBuffer:this->bufCellCounts offset:0 atIndex:5];
    [enc setBuffer:this->bufAtomFlatCell offset:0 atIndex:6];
    [enc setBuffer:this->bufAtomLocalSlot offset:0 atIndex:7];
    [enc setBuffer:this->bufSortedForces offset:0 atIndex:8];
    [enc setBuffer:this->bufAtomSortedIdx offset:0 atIndex:9];
    [enc setBytes:&prevSimParams length:sizeof(MetalSimParams) atIndex:10];
    [enc setBytes:&posParams length:sizeof(MetalDeformParams) atIndex:11];
    [enc setBytes:&nextSimParams length:sizeof(MetalSimParams) atIndex:12];
    [enc dispatchThreads:MTLSizeMake(this->numAtoms, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(this->numAtoms, kThreadgroupSize),
                              1,
                              1)];
  }

  void waitForCommandBuffer(id<MTLCommandBuffer> cmd)
  {
    [cmd waitUntilCompleted];
    if ([cmd status] == MTLCommandBufferStatusError) {
      this->needsCellCountsZero = true;
      NSError* err = [cmd error];
      const char* desc =
        err ? [[err localizedDescription] UTF8String] : "unknown Metal error";
      throw std::runtime_error(
        std::string("Metal DPD command buffer failed: ") + desc);
    }
    const CFTimeInterval gpuStart = [cmd GPUStartTime];
    const CFTimeInterval gpuEnd = [cmd GPUEndTime];
    if (gpuEnd > gpuStart) {
      this->profileTimings.gpuKernelMs += (gpuEnd - gpuStart) * 1000.0;
    }
  }

  /** Return the random number step index for the next DPD step; the counter
   * only advances when random forces are actually drawn. */
  uint64_t nextRngStep(const bool hasNoise)
  {
    const uint64_t step = this->stepCounter;
    if (hasNoise) {
      ++this->stepCounter;
    }
    return step;
  }

  void clearSlipSprings() { this->numSlipAtoms = 0u; }

  void addHostSyncTime(const std::chrono::steady_clock::time_point hostStart)
  {
    this->profileTimings.hostSyncMs +=
      std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - hostStart)
        .count();
  }

  void commitAndWait(id<MTLCommandBuffer> cmd,
                     const std::chrono::steady_clock::time_point hostStart)
  {
    [cmd commit];
    this->waitForCommandBuffer(cmd);
    this->addHostSyncTime(hostStart);
  }

  /** Keeps at most a bounded number of committed command buffers in flight;
   * any still pending are waited on (without error checks) on destruction. */
  class InFlightCommandBufferGuard
  {
  public:
    InFlightCommandBufferGuard(Impl* impl, const size_t maxInFlight)
      : impl(impl)
      , maxInFlight(maxInFlight)
    {
    }

    ~InFlightCommandBufferGuard()
    {
      for (id<MTLCommandBuffer> cmd : this->buffers) {
        [cmd waitUntilCompleted];
      }
    }

    /** Commit @p cmd, first waiting until fewer than maxInFlight are pending.
     */
    void submit(id<MTLCommandBuffer> cmd)
    {
      this->waitUntilAtMost(this->maxInFlight - 1u);
      [cmd commit];
      this->buffers.push_back(cmd);
    }

    void drainAll() { this->waitUntilAtMost(0u); }

  private:
    void waitUntilAtMost(const size_t n)
    {
      while (this->buffers.size() > n) {
        id<MTLCommandBuffer> oldest = this->buffers.front();
        this->buffers.pop_front();
        this->impl->waitForCommandBuffer(oldest);
      }
    }

    Impl* impl;
    size_t maxInFlight;
    std::deque<id<MTLCommandBuffer>> buffers;
  };

  MetalDPDStepResult collectStepResult(const double volume,
                                       const bool includeKinetic) const
  {
    MetalDPDStepResult res;
    if (this->numAtoms == 0u) {
      return res;
    }
    const uint32_t numTgs = atomThreadgroupCount(this->numAtoms);
    Eigen::Matrix3d virialStress =
      sumPartialStress(this->bufPartialStressBond, numTgs, volume);
    if (this->numSlipAtoms > 0u) {
      const uint32_t numSlipTgs =
        (this->numSlipAtoms + kThreadgroupSize - 1u) / kThreadgroupSize;
      virialStress +=
        sumPartialStress(this->bufPartialStressSlip, numSlipTgs, volume);
    }
    if (this->numAtoms > 1u) {
      virialStress += sumPartialStress(this->bufPartialStressPair,
                                       pairThreadgroupCount(this->numAtoms),
                                       volume);
    }
    res.virialPressure = virialStress.trace() / 3.0;
    res.stressTensor = virialStress;

    if (includeKinetic) {
      const Eigen::Matrix3d kinStress =
        sumPartialStress(this->bufPartialStressKin, numTgs, volume);
      res.stressTensor += kinStress;
      // Compute T from unscaled kinetic sum: kinStress.trace() * volume = sum_i
      // |v_i|^2
      res.temperature = (kinStress.trace() * volume) /
                        (3.0 * static_cast<double>(this->numAtoms));
    }
    return res;
  }
};

size_t
metalGridCellCap(const size_t numAtoms) noexcept
{
  return std::clamp(numAtoms, kMinGridCellCap, kMaxGridCells);
}

// ============================================================================
// MetalDPDBackend Public API
// ============================================================================

MetalDPDBackend::MetalDPDBackend()
{
  const MetalDPDContext& ctx = MetalDPDContext::instance();
  RUNTIME_EXP_IFN(ctx.isAvailable(),
                  "Metal DPD backend is not available: " + ctx.getInitError());
  this->impl = std::make_unique<Impl>();
}

MetalDPDBackend::~MetalDPDBackend() = default;

void
MetalDPDBackend::seed(const uint64_t seedHash,
                      const uint64_t initialStepCounter)
{
  this->impl->seed0 = static_cast<uint32_t>(seedHash & 0xFFFFFFFFULL);
  this->impl->seed1 = static_cast<uint32_t>((seedHash >> 32) & 0xFFFFFFFFULL);
  this->impl->stepCounter = initialStepCounter;
}

uint64_t
MetalDPDBackend::getStepCounter() const
{
  return this->impl->stepCounter;
}

void
MetalDPDBackend::uploadState(const Eigen::VectorXd& coordinates,
                             const Eigen::VectorXd& velocities,
                             const Eigen::VectorXd& velocitiesPlus,
                             const Eigen::VectorXd& forces,
                             const pylimer_tools::entities::Box& box)
{
  INVALIDARG_EXP_IFN(coordinates.size() % 3 == 0,
                     "Coordinates length must be a multiple of 3.");
  INVALIDARG_EXP_IFN(velocities.size() == coordinates.size(),
                     "Velocities length must match coordinates.");
  INVALIDARG_EXP_IFN(velocitiesPlus.size() == coordinates.size(),
                     "VelocitiesPlus length must match coordinates.");
  INVALIDARG_EXP_IFN(forces.size() == coordinates.size(),
                     "Forces length must match coordinates.");
  INVALIDARG_EXP_IFN(coordinates.allFinite() && velocities.allFinite() &&
                       velocitiesPlus.allFinite() && forces.allFinite(),
                     "State arrays must contain only finite values.");

  const Eigen::Index nAtomsIdx = coordinates.size() / 3;
  this->impl->numAtoms = static_cast<uint32_t>(nAtomsIdx);
  this->impl->currentBox = box;

  if (this->impl->numAtoms == 0u) {
    this->impl->clearSlipSprings();
    return;
  }

  this->impl->ensureAtomBuffers(static_cast<size_t>(this->impl->numAtoms));
  if (this->impl->topologyNumAtoms != this->impl->numAtoms) {
    uint32_t* const bondOffsetsPtr =
      static_cast<uint32_t*>([this->impl->bufAtomBondOffsets contents]);
    std::memset(bondOffsetsPtr,
                0,
                (static_cast<size_t>(this->impl->numAtoms) + 1) *
                  sizeof(uint32_t));
    this->impl->clearSlipSprings();
  }

  simd_float4* const wpPtr =
    static_cast<simd_float4*>([this->impl->bufWrappedPos contents]);
  simd_int4* const imgPtr =
    static_cast<simd_int4*>([this->impl->bufImageFlags contents]);
  simd_float4* const velPtr =
    static_cast<simd_float4*>([this->impl->bufVel contents]);
  simd_float4* const vpPtr =
    static_cast<simd_float4*>([this->impl->bufVelPlus contents]);
  simd_float4* const fPtr =
    static_cast<simd_float4*>([this->impl->bufForces contents]);

  const double* const cData = coordinates.data();

#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nAtomsIdx > 16384)
#endif
  for (Eigen::Index i = 0; i < nAtomsIdx; ++i) {
    const Eigen::Index base = 3 * i;
    double wx = 0.0;
    double wy = 0.0;
    double wz = 0.0;
    int nx = 0;
    int ny = 0;
    int nz = 0;
    box.wrapCoordinatesWithImageFlags(cData[base + 0],
                                      cData[base + 1],
                                      cData[base + 2],
                                      wx,
                                      wy,
                                      wz,
                                      nx,
                                      ny,
                                      nz);
    wpPtr[i] = simd_make_float4(static_cast<float>(wx),
                                static_cast<float>(wy),
                                static_cast<float>(wz),
                                0.0f);
    imgPtr[i] = simd_make_int4(nx, ny, nz, 0);
    velPtr[i] = toPaddedSimdFloat4(velocities, i);
    vpPtr[i] = toPaddedSimdFloat4(velocitiesPlus, i);
    fPtr[i] = toPaddedSimdFloat4(forces, i);
  }
}

void
MetalDPDBackend::uploadCovalentTopology(const int numAtoms,
                                        const int numCovalentBonds,
                                        const Eigen::ArrayXi& bondPartnersA,
                                        const Eigen::ArrayXi& bondPartnersB,
                                        const Eigen::VectorXd& bondBoxOffsets,
                                        const pylimer_tools::entities::Box& box)
{
  INVALIDARG_EXP_IFN(numAtoms >= 0, "numAtoms must be non-negative.");
  INVALIDARG_EXP_IFN(numCovalentBonds >= 0,
                     "numCovalentBonds must be non-negative.");
  const Eigen::Index nCov = static_cast<Eigen::Index>(numCovalentBonds);
  INVALIDARG_EXP_IFN(bondPartnersA.size() >= nCov,
                     "bondPartnersA size must be >= numCovalentBonds.");
  INVALIDARG_EXP_IFN(bondPartnersB.size() >= nCov,
                     "bondPartnersB size must be >= numCovalentBonds.");
  INVALIDARG_EXP_IFN(bondBoxOffsets.size() >= 3 * nCov,
                     "bondBoxOffsets size must be >= 3 * numCovalentBonds.");

  const size_t nAtomsU = static_cast<size_t>(numAtoms);
  this->impl->topologyNumAtoms = static_cast<uint32_t>(numAtoms);

  if (numAtoms == 0) {
    INVALIDARG_EXP_IFN(numCovalentBonds == 0,
                       "Cannot upload bonds when numAtoms == 0.");
    return;
  }

  this->impl->ensureAtomBuffers(nAtomsU);
  uint32_t* const offsetsPtr =
    static_cast<uint32_t*>([this->impl->bufAtomBondOffsets contents]);

  if (numCovalentBonds == 0) {
    std::memset(offsetsPtr, 0, (nAtomsU + 1) * sizeof(uint32_t));
    return;
  }

  std::vector<uint32_t> degrees(nAtomsU, 0u);
  for (Eigen::Index e = 0; e < nCov; ++e) {
    const int a = bondPartnersA[e];
    const int b = bondPartnersB[e];
    INVALIDARG_EXP_IFN(a >= 0 && a < numAtoms,
                       "bondPartnersA index out of range.");
    INVALIDARG_EXP_IFN(b >= 0 && b < numAtoms,
                       "bondPartnersB index out of range.");
    degrees[static_cast<size_t>(a)] += 1u;
    degrees[static_cast<size_t>(b)] += 1u;
  }

  offsetsPtr[0] = 0u;
  for (size_t i = 0; i < nAtomsU; ++i) {
    offsetsPtr[i + 1] = offsetsPtr[i] + degrees[i];
  }
  const uint32_t totalEntries = offsetsPtr[nAtomsU];

  if (totalEntries == 0u) {
    return;
  }

  this->impl->ensureBondAdjBuffers(static_cast<size_t>(totalEntries));
  uint32_t* const partnerPtr =
    static_cast<uint32_t*>([this->impl->bufBondAdjPartner contents]);
  simd_int4* const imagePtr =
    static_cast<simd_int4*>([this->impl->bufBondAdjImage contents]);

  std::vector<uint32_t> cursor(offsetsPtr, offsetsPtr + nAtomsU);
  for (Eigen::Index e = 0; e < nCov; ++e) {
    const size_t a = static_cast<size_t>(bondPartnersA[e]);
    const size_t b = static_cast<size_t>(bondPartnersB[e]);
    const simd_int4 image = offsetToImage(bondBoxOffsets, e, box);

    const uint32_t posA = cursor[a]++;
    partnerPtr[posA] = static_cast<uint32_t>(b);
    imagePtr[posA] = image;

    const uint32_t posB = cursor[b]++;
    partnerPtr[posB] = static_cast<uint32_t>(a);
    imagePtr[posB] = -image;
  }
}

void
MetalDPDBackend::uploadPairRepulsion(const std::vector<int>& atomTypeIdx,
                                     const Eigen::MatrixXd& table)
{
  INVALIDARG_EXP_IFN(table.rows() == table.cols(),
                     "The pair repulsion table must be square.");
  const size_t nTypes = static_cast<size_t>(table.rows());
  if (nTypes == 0) {
    this->impl->numPairTypes = 0u;
    return;
  }
  id<MTLDevice> device = MetalDPDContext::instance().getDevice();
  const size_t nAtoms = std::max<size_t>(1, atomTypeIdx.size());
  this->impl->bufAtomTypeIdx =
    utils::makeSharedBuffer(device, nAtoms * sizeof(uint32_t));
  uint32_t* const typePtr =
    static_cast<uint32_t*>([this->impl->bufAtomTypeIdx contents]);
  for (size_t i = 0; i < atomTypeIdx.size(); ++i) {
    INVALIDARG_EXP_IFN(atomTypeIdx[i] >= 0 &&
                         static_cast<size_t>(atomTypeIdx[i]) < nTypes,
                       "Atom type index out of range of the pair table.");
    typePtr[i] = static_cast<uint32_t>(atomTypeIdx[i]);
  }
  this->impl->bufPairATable =
    utils::makeSharedBuffer(device, nTypes * nTypes * sizeof(float));
  // the kernel indexes the table in row-major order
  Eigen::Map<
    Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(
    static_cast<float*>([this->impl->bufPairATable contents]),
    table.rows(),
    table.cols()) = table.cast<float>();
  this->impl->numPairTypes = static_cast<uint32_t>(nTypes);
}

void
MetalDPDBackend::uploadSlipSprings(const int numAtoms,
                                   const int numCovalentBonds,
                                   const int numSlipSprings,
                                   const Eigen::ArrayXi& bondPartnersA,
                                   const Eigen::ArrayXi& bondPartnersB,
                                   const Eigen::VectorXd& bondBoxOffsets,
                                   const std::vector<uint8_t>& slipSpringActive,
                                   const pylimer_tools::entities::Box& box)
{
  INVALIDARG_EXP_IFN(numAtoms >= 0, "numAtoms must be non-negative.");
  INVALIDARG_EXP_IFN(numCovalentBonds >= 0,
                     "numCovalentBonds must be non-negative.");
  INVALIDARG_EXP_IFN(numSlipSprings >= 0,
                     "numSlipSprings must be non-negative.");
  const Eigen::Index nCov = static_cast<Eigen::Index>(numCovalentBonds);
  const Eigen::Index nSlip = static_cast<Eigen::Index>(numSlipSprings);
  const Eigen::Index totalBonds = nCov + nSlip;
  INVALIDARG_EXP_IFN(
    bondPartnersA.size() >= totalBonds,
    "bondPartnersA size must be >= numCovalentBonds + numSlipSprings.");
  INVALIDARG_EXP_IFN(
    bondPartnersB.size() >= totalBonds,
    "bondPartnersB size must be >= numCovalentBonds + numSlipSprings.");
  INVALIDARG_EXP_IFN(
    bondBoxOffsets.size() >= 3 * totalBonds,
    "bondBoxOffsets size must be >= 3 * (numCovalentBonds + numSlipSprings).");
  INVALIDARG_EXP_IFN(slipSpringActive.size() >= static_cast<size_t>(nSlip),
                     "slipSpringActive size must be >= numSlipSprings.");

  this->impl->topologyNumAtoms = static_cast<uint32_t>(numAtoms);
  if (numAtoms == 0) {
    INVALIDARG_EXP_IFN(numSlipSprings == 0,
                       "Cannot upload slip-springs when numAtoms == 0.");
    this->impl->clearSlipSprings();
    return;
  }
  if (numSlipSprings == 0) {
    this->impl->clearSlipSprings();
    return;
  }

  this->impl->ensureAtomBuffers(static_cast<size_t>(numAtoms));

  struct SlipHalfEdge
  {
    uint32_t atom;
    uint32_t partner;
    simd_int4 image;
  };

  std::vector<SlipHalfEdge> halfEdges;
  halfEdges.reserve(static_cast<size_t>(nSlip) * 2u);

  for (Eigen::Index e = nCov; e < totalBonds; ++e) {
    const int a = bondPartnersA[e];
    const int b = bondPartnersB[e];
    INVALIDARG_EXP_IFN(a >= 0 && a < numAtoms,
                       "bondPartnersA index out of range.");
    INVALIDARG_EXP_IFN(b >= 0 && b < numAtoms,
                       "bondPartnersB index out of range.");

    if (slipSpringActive[static_cast<size_t>(e - nCov)] == 0) {
      continue;
    }

    const simd_int4 image = offsetToImage(bondBoxOffsets, e, box);
    halfEdges.push_back(SlipHalfEdge{
      static_cast<uint32_t>(a), static_cast<uint32_t>(b), image });
    halfEdges.push_back(SlipHalfEdge{
      static_cast<uint32_t>(b), static_cast<uint32_t>(a), -image });
  }

  if (halfEdges.empty()) {
    this->impl->clearSlipSprings();
    return;
  }

  std::sort(halfEdges.begin(),
            halfEdges.end(),
            [](const SlipHalfEdge& lhs, const SlipHalfEdge& rhs) {
              if (lhs.atom != rhs.atom) {
                return lhs.atom < rhs.atom;
              }
              return lhs.partner < rhs.partner;
            });

  uint32_t numSlipAtomsU = 0u;
  uint32_t prevAtom = 0u;
  for (const SlipHalfEdge& he : halfEdges) {
    if (numSlipAtomsU == 0u || he.atom != prevAtom) {
      ++numSlipAtomsU;
      prevAtom = he.atom;
    }
  }
  const uint32_t numSlipEntries = static_cast<uint32_t>(halfEdges.size());

  this->impl->ensureSlipSpringBuffers(static_cast<size_t>(numSlipAtomsU),
                                      static_cast<size_t>(numSlipEntries));

  uint32_t* const slipAtomIdxPtr =
    static_cast<uint32_t*>([this->impl->bufSlipAtomIdx contents]);
  uint32_t* const slipAtomOffsetsPtr =
    static_cast<uint32_t*>([this->impl->bufSlipAtomOffsets contents]);
  uint32_t* const slipAdjPartnerPtr =
    static_cast<uint32_t*>([this->impl->bufSlipAdjPartner contents]);
  simd_int4* const slipAdjImagePtr =
    static_cast<simd_int4*>([this->impl->bufSlipAdjImage contents]);

  uint32_t outAtomIdx = 0u;
  for (uint32_t eIdx = 0u; eIdx < numSlipEntries; ++eIdx) {
    const SlipHalfEdge& he = halfEdges[eIdx];
    if (outAtomIdx == 0u || he.atom != slipAtomIdxPtr[outAtomIdx - 1u]) {
      slipAtomIdxPtr[outAtomIdx] = he.atom;
      slipAtomOffsetsPtr[outAtomIdx] = eIdx;
      ++outAtomIdx;
    }
    slipAdjPartnerPtr[eIdx] = he.partner;
    slipAdjImagePtr[eIdx] = he.image;
  }
  slipAtomOffsetsPtr[outAtomIdx] = numSlipEntries;

  this->impl->numSlipAtoms = numSlipAtomsU;
}

MetalDPDStepResult
MetalDPDBackend::computeForcesOnly(const MetalDPDForceParams& params,
                                   const bool computeStress)
{
  validateForceParams(params);

  if (this->impl->numAtoms == 0u) {
    return MetalDPDStepResult{};
  }

  const bool hasNoise = params.sigma > 0.0;
  const MetalSimParams simParams =
    buildSimParams(this->impl->currentBox,
                   params,
                   this->impl->numAtoms,
                   this->impl->numSlipAtoms,
                   this->impl->nextRngStep(hasNoise),
                   this->impl->seed0,
                   this->impl->seed1,
                   this->impl->numPairTypes);
  if (this->impl->numAtoms > 1u) {
    this->impl->ensureCellAndSortBuffers(
      static_cast<size_t>(this->impl->numAtoms),
      static_cast<size_t>(simParams.totalCells));
  }

  const bool isOrthogonal = this->impl->currentBox.isOrthogonal();

  @autoreleasepool {
    const std::chrono::steady_clock::time_point hostStart =
      std::chrono::steady_clock::now();
    id<MTLCommandBuffer> cmd =
      [MetalDPDContext::instance().getQueue() commandBuffer];
    if (this->impl->numAtoms > 1u) {
      this->impl->encodeZeroCellCountsIfNeeded(cmd);
    }
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

    if (this->impl->numAtoms > 1u) {
      this->impl->encodeCountCells(enc, simParams, isOrthogonal);
    }
    this->impl->encodeForceEvaluationFromCountedCells(
      enc,
      simParams,
      isOrthogonal,
      params.assumeBoxLargeEnough,
      computeStress,
      hasNoise);
    if (this->impl->numAtoms > 1u) {
      this->impl->encodeApplySortedForces(enc, this->impl->numAtoms);
    }

    [enc endEncoding];
    this->impl->commitAndWait(cmd, hostStart);
  }

  if (!computeStress) {
    return MetalDPDStepResult{};
  }
  return this->impl->collectStepResult(this->impl->currentBox.getVolume(),
                                       false);
}

MetalDPDStepResult
MetalDPDBackend::runBatchedSteps(const int numSteps,
                                 const MetalDPDForceParams& params,
                                 const bool computeFinalStressAndTemp)
{
  INVALIDARG_EXP_IFN(numSteps >= 0, "numSteps must be non-negative.");
  validateForceParams(params);

  if (numSteps == 0 || this->impl->numAtoms == 0u) {
    return MetalDPDStepResult{};
  }

  const bool hasNoise = params.sigma > 0.0;
  const bool isOrthogonal = this->impl->currentBox.isOrthogonal();

  MetalSimParams simParams = buildSimParams(this->impl->currentBox,
                                            params,
                                            this->impl->numAtoms,
                                            this->impl->numSlipAtoms,
                                            this->impl->stepCounter,
                                            this->impl->seed0,
                                            this->impl->seed1,
                                            this->impl->numPairTypes);
  if (this->impl->numAtoms > 1u) {
    this->impl->ensureCellAndSortBuffers(
      static_cast<size_t>(this->impl->numAtoms),
      static_cast<size_t>(simParams.totalCells));
  }

  id<MTLCommandQueue> queue = MetalDPDContext::instance().getQueue();
  const std::chrono::steady_clock::time_point hostStart =
    std::chrono::steady_clock::now();
  Impl::InFlightCommandBufferGuard inFlight(this->impl.get(),
                                            kMaxInFlightCommandBuffers);
  const bool useCellList = this->impl->numAtoms > 1u;

  for (int batchStart = 0; batchStart < numSteps;
       batchStart += kMaxStepsPerCommandBuffer) {
    const int batchCount =
      std::min(kMaxStepsPerCommandBuffer, numSteps - batchStart);

    @autoreleasepool {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      if (useCellList) {
        this->impl->encodeZeroCellCountsIfNeeded(cmd);
      }
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

      for (int s = 0; s < batchCount; ++s) {
        const bool computeStats =
          computeFinalStressAndTemp && (batchStart + s == numSteps - 1);
        setRngStep(simParams, this->impl->nextRngStep(hasNoise));

        if (useCellList) {
          // Verlet step 2 of the previous step (within this command buffer)
          // is fused into this step's verlet step 1 + cell counting.
          this->impl->encodeVerlet1CountCells(enc,
                                              simParams,
                                              isOrthogonal,
                                              /*fusePreviousVerlet2=*/s > 0);
        } else {
          this->impl->encodeVerletStep1(enc, simParams, isOrthogonal);
        }
        this->impl->encodeForceEvaluationFromCountedCells(
          enc,
          simParams,
          isOrthogonal,
          params.assumeBoxLargeEnough,
          computeStats,
          hasNoise);
        if (!useCellList || s == batchCount - 1) {
          this->impl->encodeVerletStep2(
            enc, simParams, computeStats, /*addSortedForces=*/useCellList);
        }
      }

      [enc endEncoding];
      inFlight.submit(cmd);
    }
  }

  inFlight.drainAll();
  this->impl->addHostSyncTime(hostStart);

  if (!computeFinalStressAndTemp) {
    return MetalDPDStepResult{};
  }
  return this->impl->collectStepResult(this->impl->currentBox.getVolume(),
                                       true);
}

MetalDPDStepResult
MetalDPDBackend::runDeformingSteps(
  const int numSteps,
  const long int startStep,
  const long int totalSteps,
  const pylimer_tools::entities::Box& originalBox,
  const pylimer_tools::entities::Box& targetBox,
  const MetalDPDForceParams& params,
  const bool computeFinalStressAndTemp)
{
  INVALIDARG_EXP_IFN(numSteps >= 0, "numSteps must be non-negative.");
  INVALIDARG_EXP_IFN(startStep >= 0, "startStep must be non-negative.");
  validateForceParams(params);

  if (numSteps == 0) {
    return MetalDPDStepResult{};
  }
  INVALIDARG_EXP_IFN(totalSteps > 0,
                     "totalSteps must be positive when numSteps > 0.");

  if (this->impl->numAtoms == 0u) {
    const double finalF =
      std::clamp((1.0 + static_cast<double>(
                          startStep + static_cast<long int>(numSteps - 1))) /
                   static_cast<double>(totalSteps),
                 0.0,
                 1.0);
    this->impl->currentBox = originalBox.interpolate(targetBox, finalF);
    return MetalDPDStepResult{};
  }

  const bool hasNoise = params.sigma > 0.0;
  id<MTLCommandQueue> queue = MetalDPDContext::instance().getQueue();
  pylimer_tools::entities::Box prevBox = this->impl->currentBox;

  std::vector<pylimer_tools::entities::Box> chunkNextBoxes;
  std::vector<MetalSimParams> chunkPrevSimParams;
  std::vector<MetalSimParams> chunkNextSimParams;
  chunkNextBoxes.reserve(static_cast<size_t>(kMaxStepsPerCommandBuffer));
  chunkPrevSimParams.reserve(static_cast<size_t>(kMaxStepsPerCommandBuffer));
  chunkNextSimParams.reserve(static_cast<size_t>(kMaxStepsPerCommandBuffer));

  const std::chrono::steady_clock::time_point hostStart =
    std::chrono::steady_clock::now();
  Impl::InFlightCommandBufferGuard inFlight(this->impl.get(),
                                            kMaxInFlightCommandBuffers);

  for (int batchStart = 0; batchStart < numSteps;
       batchStart += kMaxStepsPerCommandBuffer) {
    const int batchCount =
      std::min(kMaxStepsPerCommandBuffer, numSteps - batchStart);

    const pylimer_tools::entities::Box chunkStartBox = prevBox;
    chunkNextBoxes.clear();
    chunkPrevSimParams.clear();
    chunkNextSimParams.clear();
    uint32_t maxCellsInChunk = 1u;

    for (int s = 0; s < batchCount; ++s) {
      const int globalLocalStep = batchStart + s;
      const double f =
        std::clamp((1.0 + static_cast<double>(startStep + static_cast<long int>(
                                                            globalLocalStep))) /
                     static_cast<double>(totalSteps),
                   0.0,
                   1.0);
      const pylimer_tools::entities::Box nextBox =
        originalBox.interpolate(targetBox, f);

      const uint64_t stepForRng = this->impl->nextRngStep(hasNoise);
      const MetalSimParams pParams = buildSimParams(prevBox,
                                                    params,
                                                    this->impl->numAtoms,
                                                    this->impl->numSlipAtoms,
                                                    stepForRng,
                                                    this->impl->seed0,
                                                    this->impl->seed1,
                                                    this->impl->numPairTypes);
      const MetalSimParams nParams = buildSimParams(nextBox,
                                                    params,
                                                    this->impl->numAtoms,
                                                    this->impl->numSlipAtoms,
                                                    stepForRng,
                                                    this->impl->seed0,
                                                    this->impl->seed1,
                                                    this->impl->numPairTypes);
      maxCellsInChunk = std::max(maxCellsInChunk, nParams.totalCells);

      chunkNextBoxes.push_back(nextBox);
      chunkPrevSimParams.push_back(pParams);
      chunkNextSimParams.push_back(nParams);
      prevBox = nextBox;
    }

    if (this->impl->numAtoms > 1u) {
      this->impl->ensureCellAndSortBuffers(
        static_cast<size_t>(this->impl->numAtoms),
        static_cast<size_t>(maxCellsInChunk));
    }

    @autoreleasepool {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      const bool useCellList = this->impl->numAtoms > 1u;
      if (useCellList) {
        this->impl->encodeZeroCellCountsIfNeeded(cmd);
      }
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

      pylimer_tools::entities::Box stepOldBox = chunkStartBox;
      for (int s = 0; s < batchCount; ++s) {
        const size_t sIdx = static_cast<size_t>(s);
        const int globalLocalStep = batchStart + s;
        const bool isFinalStep = (globalLocalStep == numSteps - 1);
        const bool computeStats = computeFinalStressAndTemp && isFinalStep;

        const pylimer_tools::entities::Box& stepNewBox = chunkNextBoxes[sIdx];
        const bool oldOrtho = stepOldBox.isOrthogonal();
        const bool newOrtho = stepNewBox.isOrthogonal();

        if (useCellList && s > 0) {
          this->impl->encodeVerlet2Verlet1DeformCountCells(
            enc,
            chunkPrevSimParams[sIdx],
            stepOldBox,
            stepNewBox,
            chunkNextSimParams[sIdx],
            oldOrtho && newOrtho);
        } else {
          this->impl->encodeVerletStep1(
            enc, chunkPrevSimParams[sIdx], oldOrtho);
          if (useCellList) {
            this->impl->encodeDeformPositionsCountCells(
              enc, stepOldBox, stepNewBox, chunkNextSimParams[sIdx], newOrtho);
          } else {
            this->impl->encodeDeformPositions(enc, stepOldBox, stepNewBox);
          }
        }
        this->impl->encodeForceEvaluationFromCountedCells(
          enc,
          chunkNextSimParams[sIdx],
          newOrtho,
          params.assumeBoxLargeEnough,
          computeStats,
          hasNoise);
        if (!useCellList || s == batchCount - 1) {
          this->impl->encodeVerletStep2(enc,
                                        chunkNextSimParams[sIdx],
                                        computeStats,
                                        /*addSortedForces=*/useCellList);
        }

        stepOldBox = stepNewBox;
      }

      [enc endEncoding];
      inFlight.submit(cmd);
    }
  }

  inFlight.drainAll();
  this->impl->currentBox = prevBox;
  this->impl->addHostSyncTime(hostStart);

  if (!computeFinalStressAndTemp) {
    return MetalDPDStepResult{};
  }
  return this->impl->collectStepResult(this->impl->currentBox.getVolume(),
                                       true);
}

namespace {
  void copyFloat4BufferToVector(id<MTLBuffer> buffer,
                                const Eigen::Index nAtoms,
                                Eigen::VectorXd& out)
  {
    out.resize(3 * nAtoms);
    if (nAtoms == 0) {
      return;
    }
    const Eigen::Map<const Eigen::Matrix4Xf> src =
      mapFloat4Buffer(buffer, nAtoms);
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nAtoms > 16384)
#endif
    for (Eigen::Index i = 0; i < nAtoms; ++i) {
      out.segment<3>(3 * i) = src.col(i).head<3>().cast<double>();
    }
  }
} // namespace

void
MetalDPDBackend::downloadVelocitiesAndForces(Eigen::VectorXd& velocities,
                                             Eigen::VectorXd& velocitiesPlus,
                                             Eigen::VectorXd& forces) const
{
  const Eigen::Index nAtomsIdx =
    static_cast<Eigen::Index>(this->impl->numAtoms);
  if (nAtomsIdx == 0) {
    velocities.resize(0);
    velocitiesPlus.resize(0);
    forces.resize(0);
    return;
  }
  copyFloat4BufferToVector(this->impl->bufVel, nAtomsIdx, velocities);
  copyFloat4BufferToVector(this->impl->bufVelPlus, nAtomsIdx, velocitiesPlus);
  copyFloat4BufferToVector(this->impl->bufForces, nAtomsIdx, forces);
}

void
MetalDPDBackend::addToForces(const Eigen::VectorXd& forceDelta)
{
  const Eigen::Index nAtomsIdx =
    static_cast<Eigen::Index>(this->impl->numAtoms);
  INVALIDARG_EXP_IFN(forceDelta.size() == 3 * nAtomsIdx,
                     "Force delta length must match the number of atoms.");
  if (nAtomsIdx == 0) {
    return;
  }
  simd_float4* const fPtr =
    static_cast<simd_float4*>([this->impl->bufForces contents]);
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nAtomsIdx > 16384)
#endif
  for (Eigen::Index i = 0; i < nAtomsIdx; ++i) {
    fPtr[i] += toPaddedSimdFloat4(forceDelta, i);
  }
}

void
MetalDPDBackend::addSparseForceDeltas(
  const std::vector<uint32_t>& indices,
  const std::vector<Eigen::Vector3d>& deltas)
{
  INVALIDARG_EXP_IFN(
    indices.size() == deltas.size(),
    "Sparse force delta indices and deltas must have the same length.");
  if (indices.empty() || this->impl->numAtoms == 0u) {
    return;
  }
  simd_float4* const fPtr =
    static_cast<simd_float4*>([this->impl->bufForces contents]);
  const uint32_t nAtoms = this->impl->numAtoms;
  for (size_t i = 0; i < indices.size(); ++i) {
    const uint32_t idx = indices[i];
    INVALIDARG_EXP_IFN(idx < nAtoms,
                       "Sparse force delta atom index out of range.");
    fPtr[idx] += simd_make_float4(toSimdFloat3(deltas[i]), 0.0f);
  }
}

void
MetalDPDBackend::downloadForcesOnly(Eigen::VectorXd& forces) const
{
  copyFloat4BufferToVector(this->impl->bufForces,
                           static_cast<Eigen::Index>(this->impl->numAtoms),
                           forces);
}

void
MetalDPDBackend::downloadCoordinatesOnly(
  Eigen::VectorXd& coordinates,
  const pylimer_tools::entities::Box& box) const
{
  const Eigen::Index nAtomsIdx =
    static_cast<Eigen::Index>(this->impl->numAtoms);
  coordinates.resize(3 * nAtomsIdx);
  if (nAtomsIdx == 0) {
    return;
  }

  const Eigen::Map<const Eigen::Matrix4Xf> wrapped =
    mapFloat4Buffer(this->impl->bufWrappedPos, nAtomsIdx);
  const Eigen::Map<const Eigen::Matrix4Xi> images(
    static_cast<const int*>([this->impl->bufImageFlags contents]),
    4,
    nAtomsIdx);
  const Eigen::Matrix3d& H = box.getCellMatrix();

#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nAtomsIdx > 16384)
#endif
  for (Eigen::Index i = 0; i < nAtomsIdx; ++i) {
    const Eigen::Vector3d w = wrapped.col(i).head<3>().cast<double>();
    const Eigen::Vector3d n = images.col(i).head<3>().cast<double>();
    coordinates.segment<3>(3 * i) = w + H * n;
  }
}

void
MetalDPDBackend::resetProfileTimings()
{
  this->impl->profileTimings = MetalDPDProfileTimings{};
}

MetalDPDProfileTimings
MetalDPDBackend::getProfileTimings() const
{
  return this->impl->profileTimings;
}

} // namespace pylimer_tools::sim::dpd
