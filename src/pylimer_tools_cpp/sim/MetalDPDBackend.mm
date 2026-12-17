#include "MetalDPDBackend.h"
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
#include <iostream>
#include <string>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::sim::dpd {

namespace {

  constexpr uint32_t kThreadgroupSize = 256u;
  constexpr uint32_t kScanElemsPerBlock = 512u;
  constexpr size_t kMaxGridCells = 2000000;
  constexpr int kMaxStepsPerCommandBuffer = 32;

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
    float sigmaOverSqrtDt;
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
    uint32_t pad0;
    uint32_t pad1;
    uint32_t pad2;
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
    float sigmaOverSqrtDt;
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
    uint pad0;
    uint pad1;
    uint pad2;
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

inline uint philox4x32_7_first(uint4 ctr, uint2 key)
{
    for (int r = 0; r < 7; ++r) {
        uint hi0 = mulhi(0xD2511F53u, ctr.x);
        uint lo0 = 0xD2511F53u * ctr.x;
        uint hi1 = mulhi(0xCD9E8D57u, ctr.z);
        uint lo1 = 0xCD9E8D57u * ctr.z;
        ctr = uint4(hi1 ^ ctr.y ^ key.x, lo1, hi0 ^ ctr.w ^ key.y, lo0);
        key.x += 0x9E3779B9u;
        key.y += 0xBB67AE85u;
    }
    return ctr.x;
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

// ============================================================================
// Cell List & Spatial Sorting Kernels
// ============================================================================

kernel void dpd_clear_cells(
    device uint* cellCounts [[buffer(0)]],
    constant uint& nClear [[buffer(1)]],
    uint gid [[thread_position_in_grid]])
{
    if (gid >= nClear) return;
    cellCounts[gid] = 0u;
}

kernel void dpd_count_cells(
    device const float4* wrappedPos [[buffer(0)]],
    device atomic_uint* cellCounts [[buffer(1)]],
    device uint4* atomCellCoords [[buffer(2)]],
    device uint* atomLocalSlot [[buffer(3)]],
    constant MetalSimParams& params [[buffer(4)]],
    uint i [[thread_position_in_grid]])
{
    if (i >= params.numAtoms) return;
    float3 rel = wrappedPos[i].xyz - params.origin;
    float3 frac = params.HredInv * rel;
    frac -= floor(frac);
    frac.x = (frac.x >= 1.0f || frac.x < 0.0f) ? 0.0f : frac.x;
    frac.y = (frac.y >= 1.0f || frac.y < 0.0f) ? 0.0f : frac.y;
    frac.z = (frac.z >= 1.0f || frac.z < 0.0f) ? 0.0f : frac.z;
    int3 c = int3(floor(frac * float3(params.nCells)));
    c = clamp(c, int3(0), int3(params.nCells) - 1);
    uint cx = uint(c.x);
    uint cy = uint(c.y);
    uint cz = uint(c.z);
    uint flatCell = cx + (cy + cz * params.nCells.y) * params.nCells.x;
    atomCellCoords[i] = uint4(cx, cy, cz, flatCell);
    atomLocalSlot[i] = atomic_fetch_add_explicit(&cellCounts[flatCell], 1u, memory_order_relaxed);
}

kernel void dpd_scan_blocks(
    device const uint* input [[buffer(0)]],
    device uint* output [[buffer(1)]],
    device uint* blockSums [[buffer(2)]],
    constant uint& n [[buffer(3)]],
    uint lid [[thread_position_in_threadgroup]],
    uint tg_id [[threadgroup_position_in_grid]])
{
    threadgroup uint sdata[512];
    uint base = tg_id * 512u;
    uint idx0 = base + lid;
    uint idx1 = base + lid + 256u;
    sdata[lid] = (idx0 < n) ? input[idx0] : 0u;
    sdata[lid + 256u] = (idx1 < n) ? input[idx1] : 0u;
    threadgroup_barrier(mem_flags::mem_threadgroup);

    uint offset = 1u;
    for (uint d = 256u; d > 0u; d >>= 1u) {
        if (lid < d) {
            uint ai = offset * (2u * lid + 1u) - 1u;
            uint bi = offset * (2u * lid + 2u) - 1u;
            sdata[bi] += sdata[ai];
        }
        offset <<= 1u;
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }

    if (lid == 0u) {
        blockSums[tg_id] = sdata[511u];
        sdata[511u] = 0u;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    for (uint d = 1u; d < 512u; d <<= 1u) {
        offset >>= 1u;
        if (lid < d) {
            uint ai = offset * (2u * lid + 1u) - 1u;
            uint bi = offset * (2u * lid + 2u) - 1u;
            uint t = sdata[ai];
            sdata[ai] = sdata[bi];
            sdata[bi] += t;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }

    if (idx0 < n) {
        output[idx0] = sdata[lid];
    }
    if (idx1 < n) {
        output[idx1] = sdata[lid + 256u];
    }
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
    uint base = tg_id * 512u;
    uint idx0 = base + lid;
    uint idx1 = base + lid + 256u;
    if (idx0 < n) {
        output[idx0] += bsum;
    }
    if (idx1 < n) {
        output[idx1] += bsum;
    }
}

kernel void dpd_scatter_atoms(
    device const uint* cellOffsets [[buffer(0)]],
    device const uint4* atomCellCoords [[buffer(1)]],
    device const uint* atomLocalSlot [[buffer(2)]],
    device const float4* wrappedPos [[buffer(3)]],
    device const float4* vel [[buffer(4)]],
    device float4* sortedPos [[buffer(5)]],
    device float4* sortedVel [[buffer(6)]],
    device uint* sortedOrigIdx [[buffer(7)]],
    device uint4* sortedCellCoords [[buffer(8)]],
    constant uint& numAtoms [[buffer(9)]],
    uint i [[thread_position_in_grid]])
{
    if (i >= numAtoms) return;
    uint4 cc = atomCellCoords[i];
    uint dest = cellOffsets[cc.w] + atomLocalSlot[i];
    sortedPos[dest] = wrappedPos[i];
    sortedVel[dest] = vel[i];
    sortedOrigIdx[dest] = i;
    sortedCellCoords[dest] = cc;
}

// ============================================================================
// Bond Force Kernel (Zero-Atomic CSR Adjacency)
// ============================================================================

kernel void dpd_bond_forces(
    device const float4* wrappedPos [[buffer(0)]],
    device const int4* imageFlags [[buffer(1)]],
    device const uint* atomBondOffsets [[buffer(2)]],
    device const uint* bondAdjPartner [[buffer(3)]],
    device const float4* bondAdjOffset [[buffer(4)]],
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
        float3 f = float3(0.0f);
        uint start = atomBondOffsets[i];
        uint end = atomBondOffsets[i + 1u];
        for (uint e = start; e < end; ++e) {
            uint j = bondAdjPartner[e];
            int3 dImg = imageFlags[j].xyz - imgI;
            float3 dr = (wrappedPos[j].xyz - posI) + (params.H * float3(dImg)) + bondAdjOffset[e].xyz;
            if (kAssumeBoxLargeEnough) {
                if (kIsOrthogonal) {
                    dr = handle_pbc_orthogonal(dr, params);
                } else {
                    dr = handle_pbc_triclinic(dr, params);
                }
            }
            f += params.k * dr;
            if (kComputeStress) {
                float factor = -0.5f * params.k;
                s_xx += factor * dr.x * dr.x;
                s_yy += factor * dr.y * dr.y;
                s_zz += factor * dr.z * dr.z;
                s_xy += factor * dr.x * dr.y;
                s_xz += factor * dr.x * dr.z;
                s_yz += factor * dr.y * dr.z;
            }
        }
        forces[i] = float4(f, 0.0f);
    }

    if (kComputeStress) {
        reduce_stress6(s_xx, s_yy, s_zz, s_xy, s_xz, s_yz,
                       shared, partialStress, tg_id, simd_lane, simd_id, simd_width, tg_size);
    }
}

// ============================================================================
// DPD Pair Force Kernel (Zero-Atomic Full-Neighbor + Symmetric Philox-4x32-7)
// ============================================================================

kernel void dpd_pair_forces(
    device const float4* sortedPos [[buffer(0)]],
    device const float4* sortedVel [[buffer(1)]],
    device const uint* sortedOrigIdx [[buffer(2)]],
    device const uint4* sortedCellCoords [[buffer(3)]],
    device const uint* cellOffsets [[buffer(4)]],
    device float4* forces [[buffer(5)]],
    device float* partialStress [[buffer(6)]],
    constant MetalSimParams& params [[buffer(7)]],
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
        uint origI = sortedOrigIdx[s];
        float3 posI = sortedPos[s].xyz;
        float3 velI = sortedVel[s].xyz;
        uint3 c = sortedCellCoords[s].xyz;
        int3 nCellsI = int3(params.nCells);

        int zStart = (params.fullAxisMask & 4u) ? 0 : (int(c.z) - params.halfSpan.z);
        int zEnd   = (params.fullAxisMask & 4u) ? nCellsI.z : (int(c.z) + params.halfSpan.z + 1);
        int yStart = (params.fullAxisMask & 2u) ? 0 : (int(c.y) - params.halfSpan.y);
        int yEnd   = (params.fullAxisMask & 2u) ? nCellsI.y : (int(c.y) + params.halfSpan.y + 1);
        int xStart = (params.fullAxisMask & 1u) ? 0 : (int(c.x) - params.halfSpan.x);
        int xEnd   = (params.fullAxisMask & 1u) ? nCellsI.x : (int(c.x) + params.halfSpan.x + 1);

        float3 f_pair = float3(0.0f);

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
                            float invR = rsqrt(r2);
                            float r = r2 * invR;
                            float wR = 1.0f - r * params.invCutoff;
                            float3 e_ij = dr * invR;
                            float3 velJ = sortedVel[p].xyz;
                            float f_mag = params.A * wR - params.gamma * (wR * wR) * dot(e_ij, velI - velJ);
                            if (kHasNoise) {
                                uint origJ = sortedOrigIdx[p];
                                uint lo = min(origI, origJ);
                                uint hi = max(origI, origJ);
                                uint c0 = philox4x32_7_first(
                                    uint4(lo, hi, params.stepLo, params.stepHi),
                                    uint2(params.seed0, params.seed1));
                                float u01 = fma(float(c0 >> 8),
                                                5.9604644775390625e-8f,
                                                2.9802322387695312e-8f);
                                float theta = (u01 * 2.0f - 1.0f) * 1.7320508075688772f;
                                f_mag += params.sigmaOverSqrtDt * wR * theta;
                            }
                            f_pair += f_mag * e_ij;
                            if (kComputeStress) {
                                float factor = 0.5f * f_mag * invR;
                                s_xx += factor * dr.x * dr.x;
                                s_yy += factor * dr.y * dr.y;
                                s_zz += factor * dr.z * dr.z;
                                s_xy += factor * dr.x * dr.y;
                                s_xz += factor * dr.x * dr.z;
                                s_yz += factor * dr.y * dr.z;
                            }
                        }
                    }
                }
            }
        }

        forces[origI] += float4(f_pair, 0.0f);
    }

    if (kComputeStress) {
        reduce_stress6(s_xx, s_yy, s_zz, s_xy, s_xz, s_yz,
                       shared, partialStress, tg_id, simd_lane, simd_id, simd_width, tg_size);
    }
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
    float3 v = vel[i].xyz;
    float3 f = forces[i].xyz;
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
}

kernel void dpd_verlet_step2(
    device float4* vel [[buffer(0)]],
    device const float4* velPlus [[buffer(1)]],
    device const float4* forces [[buffer(2)]],
    device float* partialStressKin [[buffer(3)]],
    constant MetalSimParams& params [[buffer(4)]],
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
        float3 v = velPlus[i].xyz + params.halfDt * forces[i].xyz;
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
    float3 wTemp = params.newOrigin + params.F * (wrappedPos[i].xyz - params.oldOrigin);
    float3 frac = params.newHinv * (wTemp - params.newOrigin);
    int3 dn = int3(floor(frac));
    float3 wNew = wTemp - params.newH * float3(dn);
    wrappedPos[i] = float4(wNew, 0.0f);
    imageFlags[i] = int4(imageFlags[i].xyz + dn, 0);
}

kernel void dpd_deform_bonds(
    device float4* bondAdjOffset [[buffer(0)]],
    constant MetalDeformParams& params [[buffer(1)]],
    uint e [[thread_position_in_grid]])
{
    if (e >= params.count) return;
    bondAdjOffset[e] = float4(params.F * bondAdjOffset[e].xyz, 0.0f);
}
)";

  inline simd_float3 toSimdFloat3(const Eigen::Vector3d& v)
  {
    return simd_make_float3(static_cast<float>(v[0]),
                            static_cast<float>(v[1]),
                            static_cast<float>(v[2]));
  }

  inline simd_float3x3 toSimdFloat3x3(const Eigen::Matrix3d& m)
  {
    return simd_matrix(simd_make_float3(static_cast<float>(m(0, 0)),
                                        static_cast<float>(m(1, 0)),
                                        static_cast<float>(m(2, 0))),
                       simd_make_float3(static_cast<float>(m(0, 1)),
                                        static_cast<float>(m(1, 1)),
                                        static_cast<float>(m(2, 1))),
                       simd_make_float3(static_cast<float>(m(0, 2)),
                                        static_cast<float>(m(1, 2)),
                                        static_cast<float>(m(2, 2))));
  }

  inline size_t growCapacity(const size_t required, const size_t current)
  {
    return std::max(required, current + (current / 2));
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

  inline MetalSimParams buildSimParams(const pylimer_tools::entities::Box& box,
                                       const MetalDPDForceParams& params,
                                       const uint32_t numAtoms,
                                       const uint64_t stepCounter,
                                       const uint32_t seed0,
                                       const uint32_t seed1)
  {
    const Eigen::Array3d perpL = box.getReducedPerpendicularThicknesses();
    const std::array<size_t, 3> dims =
      pylimer_tools::utils::computePeriodicGridDims(
        perpL, params.cutoff, kMaxGridCells);

    uint32_t fullAxisMask = 0u;
    std::array<int32_t, 3> halfSpanArr = { 1, 1, 1 };
    for (size_t d = 0; d < 3; ++d) {
      const Eigen::Index dIdx = static_cast<Eigen::Index>(d);
      const double bucketWidth = perpL[dIdx] / static_cast<double>(dims[d]);
      const double neededCells = std::ceil(params.cutoff / bucketWidth);
      const double maxCellsD = static_cast<double>(dims[d]);
      long int hs = 1;
      if (!std::isfinite(neededCells) || neededCells >= maxCellsD) {
        hs = static_cast<long int>(dims[d]);
      } else {
        hs = static_cast<long int>(neededCells);
        if (std::fma(static_cast<double>(hs), bucketWidth, -params.cutoff) <
              0.0 &&
            hs < static_cast<long int>(dims[d])) {
          hs += 1;
        }
        hs = std::max<long int>(1, hs);
      }
      if (hs >= static_cast<long int>(dims[d]) ||
          2 * hs + 1 >= static_cast<long int>(dims[d])) {
        fullAxisMask |= (1u << static_cast<uint32_t>(d));
        halfSpanArr[d] = 0;
      } else {
        halfSpanArr[d] = static_cast<int32_t>(hs);
      }
    }

    MetalSimParams out = {};
    out.H = toSimdFloat3x3(box.getCellMatrix());
    out.Hinv = toSimdFloat3x3(box.getInverseCellMatrix());
    const Eigen::Matrix3d& Hred = box.getReducedCellMatrix();
    out.Hred = toSimdFloat3x3(Hred);
    out.HredInv = toSimdFloat3x3(box.getReducedInverseCellMatrix());
    out.origin = toSimdFloat3(box.getOrigin());
    const Eigen::Array3d boxL = box.getL();
    out.boxL = simd_make_float3(static_cast<float>(boxL[0]),
                                static_cast<float>(boxL[1]),
                                static_cast<float>(boxL[2]));
    out.invBoxL = simd_make_float3(static_cast<float>(1.0 / boxL[0]),
                                   static_cast<float>(1.0 / boxL[1]),
                                   static_cast<float>(1.0 / boxL[2]));
    out.nCells = simd_make_uint3(static_cast<uint32_t>(dims[0]),
                                 static_cast<uint32_t>(dims[1]),
                                 static_cast<uint32_t>(dims[2]));
    out.halfSpan =
      simd_make_int3(halfSpanArr[0], halfSpanArr[1], halfSpanArr[2]);

    static constexpr std::array<std::array<int, 3>, 13> kVoronoiTriplets = { {
      { 1, 0, 0 },
      { 0, 1, 0 },
      { 0, 0, 1 },
      { 1, 1, 0 },
      { 1, -1, 0 },
      { 1, 0, 1 },
      { 1, 0, -1 },
      { 0, 1, 1 },
      { 0, 1, -1 },
      { 1, 1, 1 },
      { 1, 1, -1 },
      { 1, -1, 1 },
      { 1, -1, -1 },
    } };
    double minVecNormSq = std::numeric_limits<double>::infinity();
    for (size_t idx = 0; idx < 13; ++idx) {
      const std::array<int, 3>& t = kVoronoiTriplets[idx];
      const Eigen::Vector3d w = static_cast<double>(t[0]) * Hred.col(0) +
                                static_cast<double>(t[1]) * Hred.col(1) +
                                static_cast<double>(t[2]) * Hred.col(2);
      const double normSq = w.squaredNorm();
      out.voronoiVecs[idx] = simd_make_float4(static_cast<float>(w[0]),
                                              static_cast<float>(w[1]),
                                              static_cast<float>(w[2]),
                                              static_cast<float>(0.5 * normSq));
      minVecNormSq = std::min(minVecNormSq, normSq);
    }
    out.safeInscribedRadiusSq = static_cast<float>(0.249999 * minVecNormSq);
    out.fullAxisMask = fullAxisMask;
    out.numAtoms = numAtoms;
    out.totalCells = static_cast<uint32_t>(dims[0] * dims[1] * dims[2]);
    out.A = static_cast<float>(params.A);
    out.gamma = static_cast<float>(params.gamma);
    out.sigmaOverSqrtDt =
      static_cast<float>(params.sigma / std::sqrt(params.dt));
    out.k = static_cast<float>(params.k);
    out.dt = static_cast<float>(params.dt);
    out.halfDt = static_cast<float>(0.5 * params.dt);
    out.lambdaDt = static_cast<float>(params.lambda * params.dt);
    out.cutoffSq = static_cast<float>(params.cutoff * params.cutoff);
    out.invCutoff = static_cast<float>(1.0 / params.cutoff);
    out.stepLo = static_cast<uint32_t>(stepCounter & 0xFFFFFFFFULL);
    out.stepHi = static_cast<uint32_t>((stepCounter >> 32) & 0xFFFFFFFFULL);
    out.seed0 = seed0;
    out.seed1 = seed1;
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
    double sxx = 0.0;
    double syy = 0.0;
    double szz = 0.0;
    double sxy = 0.0;
    double sxz = 0.0;
    double syz = 0.0;
    for (uint32_t t = 0; t < numTgs; ++t) {
      const uint32_t base = t * 6u;
      sxx += static_cast<double>(ptr[base + 0u]);
      syy += static_cast<double>(ptr[base + 1u]);
      szz += static_cast<double>(ptr[base + 2u]);
      sxy += static_cast<double>(ptr[base + 3u]);
      sxz += static_cast<double>(ptr[base + 4u]);
      syz += static_cast<double>(ptr[base + 5u]);
    }
    const double invV = 1.0 / volume;
    Eigen::Matrix3d m = Eigen::Matrix3d::Zero();
    m(0, 0) = sxx * invV;
    m(1, 1) = syy * invV;
    m(2, 2) = szz * invV;
    m(0, 1) = sxy * invV;
    m(1, 0) = sxy * invV;
    m(0, 2) = sxz * invV;
    m(2, 0) = sxz * invV;
    m(1, 2) = syz * invV;
    m(2, 1) = syz * invV;
    return m;
  }

  // ============================================================================
  // Process-Wide Metal Context Singleton
  // ============================================================================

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
    id<MTLDevice> getDevice() const { return this->device; }
    id<MTLCommandQueue> getQueue() const { return this->queue; }

    id<MTLComputePipelineState> getClearCellsPipe() const
    {
      return this->pipeClearCells;
    }
    id<MTLComputePipelineState> getCountCellsPipe() const
    {
      return this->pipeCountCells;
    }
    id<MTLComputePipelineState> getScanBlocksPipe() const
    {
      return this->pipeScanBlocks;
    }
    id<MTLComputePipelineState> getScanAddBlockSumsPipe() const
    {
      return this->pipeScanAddBlockSums;
    }
    id<MTLComputePipelineState> getScatterAtomsPipe() const
    {
      return this->pipeScatterAtoms;
    }
    id<MTLComputePipelineState> getDeformPositionsPipe() const
    {
      return this->pipeDeformPositions;
    }
    id<MTLComputePipelineState> getDeformBondsPipe() const
    {
      return this->pipeDeformBonds;
    }

    id<MTLComputePipelineState> getBondForcesPipe(
      const bool isOrthogonal,
      const bool computeStress,
      const bool assumeBoxLargeEnough) const
    {
      const size_t idx = (isOrthogonal ? 4u : 0u) | (computeStress ? 2u : 0u) |
                         (assumeBoxLargeEnough ? 1u : 0u);
      return this->pipesBondForces[idx];
    }

    id<MTLComputePipelineState> getPairForcesPipe(const bool isOrthogonal,
                                                  const bool computeStress,
                                                  const bool hasNoise) const
    {
      const size_t idx = (isOrthogonal ? 4u : 0u) | (computeStress ? 2u : 0u) |
                         (hasNoise ? 1u : 0u);
      return this->pipesPairForces[idx];
    }

    id<MTLComputePipelineState> getVerletStep1Pipe(
      const bool isOrthogonal) const
    {
      return this->pipesVerletStep1[isOrthogonal ? 1u : 0u];
    }

    id<MTLComputePipelineState> getVerletStep2Pipe(
      const bool computeStress) const
    {
      return this->pipesVerletStep2[computeStress ? 1u : 0u];
    }

  private:
    MetalDPDContext()
    {
      @autoreleasepool {
        this->device = MTLCreateSystemDefaultDevice();
        if (!this->device) {
          this->initError = "No Metal device found.";
          return;
        }

        this->queue = [this->device newCommandQueue];
        if (!this->queue) {
          this->initError = "Failed to create Metal command queue.";
          return;
        }

        NSError* error = nil;
        NSString* source = [NSString stringWithUTF8String:kMetalDPDShaders];
        id<MTLLibrary> library = [this->device newLibraryWithSource:source
                                                            options:nil
                                                              error:&error];
        if (!library) {
          const char* desc =
            error ? [[error localizedDescription] UTF8String] : "unknown error";
          this->initError =
            std::string("Failed to compile Metal DPD shaders: ") + desc;
          std::cerr << this->initError << std::endl;
          return;
        }

        auto makeBasicPipe =
          [&](NSString* name) -> id<MTLComputePipelineState> {
          id<MTLFunction> fn = [library newFunctionWithName:name];
          if (!fn) {
            this->initError = std::string("Missing Metal kernel function: ") +
                              [name UTF8String];
            return nil;
          }
          NSError* pipeErr = nil;
          id<MTLComputePipelineState> pipe =
            [this->device newComputePipelineStateWithFunction:fn
                                                        error:&pipeErr];
          if (!pipe) {
            const char* desc = pipeErr
                                 ? [[pipeErr localizedDescription] UTF8String]
                                 : "unknown error";
            this->initError = std::string("Failed to build pipeline for ") +
                              [name UTF8String] + ": " + desc;
          }
          return pipe;
        };

        auto makeSpecializedPipe =
          [&](NSString* name,
              const bool isOrtho,
              const bool computeStress,
              const bool hasNoise,
              const bool assumeBoxLargeEnough) -> id<MTLComputePipelineState> {
          MTLFunctionConstantValues* constants =
            [[MTLFunctionConstantValues alloc] init];
          [constants setConstantValue:&isOrtho type:MTLDataTypeBool atIndex:0];
          [constants setConstantValue:&computeStress
                                 type:MTLDataTypeBool
                              atIndex:1];
          [constants setConstantValue:&hasNoise type:MTLDataTypeBool atIndex:2];
          [constants setConstantValue:&assumeBoxLargeEnough
                                 type:MTLDataTypeBool
                              atIndex:3];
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
            [this->device newComputePipelineStateWithFunction:fn
                                                        error:&pipeErr];
          if (!pipe) {
            const char* desc = pipeErr
                                 ? [[pipeErr localizedDescription] UTF8String]
                                 : "unknown error";
            this->initError = std::string("Failed to build pipeline for ") +
                              [name UTF8String] + ": " + desc;
          }
          return pipe;
        };

        this->pipeClearCells = makeBasicPipe(@"dpd_clear_cells");
        this->pipeCountCells = makeBasicPipe(@"dpd_count_cells");
        this->pipeScanBlocks = makeBasicPipe(@"dpd_scan_blocks");
        this->pipeScanAddBlockSums = makeBasicPipe(@"dpd_scan_add_block_sums");
        this->pipeScatterAtoms = makeBasicPipe(@"dpd_scatter_atoms");
        this->pipeDeformPositions = makeBasicPipe(@"dpd_deform_positions");
        this->pipeDeformBonds = makeBasicPipe(@"dpd_deform_bonds");

        if (!this->pipeClearCells || !this->pipeCountCells ||
            !this->pipeScanBlocks || !this->pipeScanAddBlockSums ||
            !this->pipeScatterAtoms || !this->pipeDeformPositions ||
            !this->pipeDeformBonds) {
          std::cerr << this->initError << std::endl;
          return;
        }

        for (size_t idx = 0; idx < 8; ++idx) {
          const bool isOrtho = (idx & 4u) != 0;
          const bool computeStress = (idx & 2u) != 0;
          const bool assumeLarge = (idx & 1u) != 0;
          this->pipesBondForces[idx] = makeSpecializedPipe(
            @"dpd_bond_forces", isOrtho, computeStress, false, assumeLarge);
          if (!this->pipesBondForces[idx]) {
            std::cerr << this->initError << std::endl;
            return;
          }
        }

        for (size_t idx = 0; idx < 8; ++idx) {
          const bool isOrtho = (idx & 4u) != 0;
          const bool computeStress = (idx & 2u) != 0;
          const bool hasNoise = (idx & 1u) != 0;
          this->pipesPairForces[idx] = makeSpecializedPipe(
            @"dpd_pair_forces", isOrtho, computeStress, hasNoise, false);
          if (!this->pipesPairForces[idx]) {
            std::cerr << this->initError << std::endl;
            return;
          }
        }

        for (size_t idx = 0; idx < 2; ++idx) {
          const bool isOrtho = (idx != 0);
          this->pipesVerletStep1[idx] = makeSpecializedPipe(
            @"dpd_verlet_step1", isOrtho, false, false, false);
          if (!this->pipesVerletStep1[idx]) {
            std::cerr << this->initError << std::endl;
            return;
          }
        }

        for (size_t idx = 0; idx < 2; ++idx) {
          const bool computeStress = (idx != 0);
          this->pipesVerletStep2[idx] = makeSpecializedPipe(
            @"dpd_verlet_step2", false, computeStress, false, false);
          if (!this->pipesVerletStep2[idx]) {
            std::cerr << this->initError << std::endl;
            return;
          }
        }

        this->available = true;
      }
    }

    bool available = false;
    std::string initError;
    id<MTLDevice> device = nil;
    id<MTLCommandQueue> queue = nil;

    id<MTLComputePipelineState> pipeClearCells = nil;
    id<MTLComputePipelineState> pipeCountCells = nil;
    id<MTLComputePipelineState> pipeScanBlocks = nil;
    id<MTLComputePipelineState> pipeScanAddBlockSums = nil;
    id<MTLComputePipelineState> pipeScatterAtoms = nil;
    id<MTLComputePipelineState> pipeDeformPositions = nil;
    id<MTLComputePipelineState> pipeDeformBonds = nil;
    std::array<id<MTLComputePipelineState>, 8> pipesBondForces{};
    std::array<id<MTLComputePipelineState>, 8> pipesPairForces{};
    std::array<id<MTLComputePipelineState>, 2> pipesVerletStep1{};
    std::array<id<MTLComputePipelineState>, 2> pipesVerletStep2{};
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
  uint32_t numActiveBondEntries = 0;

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

  // Sorted pair-force scratch buffers
  id<MTLBuffer> bufAtomCellCoords = nil;
  id<MTLBuffer> bufAtomLocalSlot = nil;
  id<MTLBuffer> bufSortedPos = nil;
  id<MTLBuffer> bufSortedVel = nil;
  id<MTLBuffer> bufSortedOrigIdx = nil;
  id<MTLBuffer> bufSortedCellCoords = nil;
  size_t capSortedAtoms = 0;

  // CSR bond adjacency buffers
  id<MTLBuffer> bufBondAdjPartner = nil;
  id<MTLBuffer> bufBondAdjOffset = nil;
  size_t capBondAdj = 0;

  // Cell list + scan buffers
  id<MTLBuffer> bufCellCounts = nil;
  id<MTLBuffer> bufCellOffsets = nil;
  size_t capCells = 0;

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

  void ensureAtomBuffers(const size_t nAtoms)
  {
    const size_t reqAtoms = std::max<size_t>(1, nAtoms);
    id<MTLDevice> device = MetalDPDContext::instance().getDevice();
    if (!this->bufWrappedPos || this->capAtoms < reqAtoms) {
      const size_t newCap = growCapacity(reqAtoms, this->capAtoms);
      this->bufWrappedPos =
        [device newBufferWithLength:newCap * sizeof(simd_float4)
                            options:MTLResourceStorageModeShared];
      this->bufImageFlags =
        [device newBufferWithLength:newCap * sizeof(simd_int4)
                            options:MTLResourceStorageModeShared];
      this->bufVel = [device newBufferWithLength:newCap * sizeof(simd_float4)
                                         options:MTLResourceStorageModeShared];
      this->bufVelPlus =
        [device newBufferWithLength:newCap * sizeof(simd_float4)
                            options:MTLResourceStorageModeShared];
      this->bufForces =
        [device newBufferWithLength:newCap * sizeof(simd_float4)
                            options:MTLResourceStorageModeShared];
      this->bufAtomBondOffsets =
        [device newBufferWithLength:(newCap + 1) * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      std::memset([this->bufAtomBondOffsets contents],
                  0,
                  (newCap + 1) * sizeof(uint32_t));
      this->capAtoms = newCap;
    }

    if (!this->bufBondAdjPartner) {
      this->capBondAdj = 16;
      this->bufBondAdjPartner =
        [device newBufferWithLength:this->capBondAdj * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      this->bufBondAdjOffset =
        [device newBufferWithLength:this->capBondAdj * sizeof(simd_float4)
                            options:MTLResourceStorageModeShared];
    }

    const size_t numTgs =
      std::max<size_t>(1, (reqAtoms + kThreadgroupSize - 1) / kThreadgroupSize);
    if (!this->bufPartialStressBond || this->capPartialTgs < numTgs) {
      const size_t newCap = growCapacity(numTgs, this->capPartialTgs);
      this->bufPartialStressBond =
        [device newBufferWithLength:newCap * 6 * sizeof(float)
                            options:MTLResourceStorageModeShared];
      this->bufPartialStressPair =
        [device newBufferWithLength:newCap * 6 * sizeof(float)
                            options:MTLResourceStorageModeShared];
      this->bufPartialStressKin =
        [device newBufferWithLength:newCap * 6 * sizeof(float)
                            options:MTLResourceStorageModeShared];
      this->capPartialTgs = newCap;
    }
  }

  void ensureBondAdjBuffers(const size_t nEntries)
  {
    const size_t req = std::max<size_t>(16, nEntries);
    if (!this->bufBondAdjPartner || this->capBondAdj < req) {
      id<MTLDevice> device = MetalDPDContext::instance().getDevice();
      const size_t newCap = growCapacity(req, this->capBondAdj);
      this->bufBondAdjPartner =
        [device newBufferWithLength:newCap * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      this->bufBondAdjOffset =
        [device newBufferWithLength:newCap * sizeof(simd_float4)
                            options:MTLResourceStorageModeShared];
      this->capBondAdj = newCap;
    }
  }

  void ensureCellAndSortBuffers(const size_t nAtoms, const size_t totalCells)
  {
    id<MTLDevice> device = MetalDPDContext::instance().getDevice();
    const size_t reqAtoms = std::max<size_t>(1, nAtoms);
    if (!this->bufAtomCellCoords || this->capSortedAtoms < reqAtoms) {
      const size_t newCap = growCapacity(reqAtoms, this->capSortedAtoms);
      this->bufAtomCellCoords =
        [device newBufferWithLength:newCap * sizeof(simd_uint4)
                            options:MTLResourceStorageModeShared];
      this->bufAtomLocalSlot =
        [device newBufferWithLength:newCap * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      this->bufSortedPos =
        [device newBufferWithLength:newCap * sizeof(simd_float4)
                            options:MTLResourceStorageModeShared];
      this->bufSortedVel =
        [device newBufferWithLength:newCap * sizeof(simd_float4)
                            options:MTLResourceStorageModeShared];
      this->bufSortedOrigIdx =
        [device newBufferWithLength:newCap * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      this->bufSortedCellCoords =
        [device newBufferWithLength:newCap * sizeof(simd_uint4)
                            options:MTLResourceStorageModeShared];
      this->capSortedAtoms = newCap;
    }

    const size_t nScan = std::max<size_t>(2, totalCells + 1);
    if (!this->bufCellCounts || this->capCells < nScan) {
      const size_t newCap = growCapacity(nScan, this->capCells);
      this->bufCellCounts =
        [device newBufferWithLength:newCap * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      this->bufCellOffsets =
        [device newBufferWithLength:newCap * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      this->capCells = newCap;
    }

    const size_t reqB1 = std::max<size_t>(
      1, (nScan + kScanElemsPerBlock - 1) / kScanElemsPerBlock);
    if (!this->bufBlockSums1 || this->capBlockSums1 < reqB1) {
      const size_t newCap = growCapacity(reqB1, this->capBlockSums1);
      this->bufBlockSums1 =
        [device newBufferWithLength:newCap * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      this->bufBlockSums1Scanned =
        [device newBufferWithLength:newCap * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      this->capBlockSums1 = newCap;
    }

    const size_t reqB2 = std::max<size_t>(
      1, (reqB1 + kScanElemsPerBlock - 1) / kScanElemsPerBlock);
    if (!this->bufBlockSums2 || this->capBlockSums2 < reqB2) {
      const size_t newCap = growCapacity(reqB2, this->capBlockSums2);
      this->bufBlockSums2 =
        [device newBufferWithLength:newCap * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      this->bufBlockSums2Scanned =
        [device newBufferWithLength:newCap * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
      this->capBlockSums2 = newCap;
    }

    if (!this->bufBlockSumsDummy) {
      this->bufBlockSumsDummy =
        [device newBufferWithLength:4 * sizeof(uint32_t)
                            options:MTLResourceStorageModeShared];
    }
  }

  void encodePrefixSum(id<MTLComputeCommandEncoder> enc, const uint32_t nScan)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    id<MTLComputePipelineState> pipeScan = ctx.getScanBlocksPipe();
    id<MTLComputePipelineState> pipeAdd = ctx.getScanAddBlockSumsPipe();

    const uint32_t numBlocks1 =
      (nScan + kScanElemsPerBlock - 1u) / kScanElemsPerBlock;

    [enc setComputePipelineState:pipeScan];
    [enc setBuffer:this->bufCellCounts offset:0 atIndex:0];
    [enc setBuffer:this->bufCellOffsets offset:0 atIndex:1];
    [enc setBuffer:this->bufBlockSums1 offset:0 atIndex:2];
    [enc setBytes:&nScan length:sizeof(uint32_t) atIndex:3];
    [enc dispatchThreadgroups:MTLSizeMake(numBlocks1, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

    if (numBlocks1 <= 1u) {
      return;
    }

    const uint32_t numBlocks2 =
      (numBlocks1 + kScanElemsPerBlock - 1u) / kScanElemsPerBlock;

    [enc setComputePipelineState:pipeScan];
    [enc setBuffer:this->bufBlockSums1 offset:0 atIndex:0];
    [enc setBuffer:this->bufBlockSums1Scanned offset:0 atIndex:1];
    [enc setBuffer:this->bufBlockSums2 offset:0 atIndex:2];
    [enc setBytes:&numBlocks1 length:sizeof(uint32_t) atIndex:3];
    [enc dispatchThreadgroups:MTLSizeMake(numBlocks2, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

    if (numBlocks2 > 1u) {
      RUNTIME_EXP_IFN(
        numBlocks2 <= kScanElemsPerBlock,
        "Cell grid exceeds 3-level prefix sum capacity (134M cells).");
      [enc setComputePipelineState:pipeScan];
      [enc setBuffer:this->bufBlockSums2 offset:0 atIndex:0];
      [enc setBuffer:this->bufBlockSums2Scanned offset:0 atIndex:1];
      [enc setBuffer:this->bufBlockSumsDummy offset:0 atIndex:2];
      [enc setBytes:&numBlocks2 length:sizeof(uint32_t) atIndex:3];
      [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
      [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

      [enc setComputePipelineState:pipeAdd];
      [enc setBuffer:this->bufBlockSums1Scanned offset:0 atIndex:0];
      [enc setBuffer:this->bufBlockSums2Scanned offset:0 atIndex:1];
      [enc setBytes:&numBlocks1 length:sizeof(uint32_t) atIndex:2];
      [enc dispatchThreadgroups:MTLSizeMake(numBlocks2, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
      [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
    }

    [enc setComputePipelineState:pipeAdd];
    [enc setBuffer:this->bufCellOffsets offset:0 atIndex:0];
    [enc setBuffer:this->bufBlockSums1Scanned offset:0 atIndex:1];
    [enc setBytes:&nScan length:sizeof(uint32_t) atIndex:2];
    [enc dispatchThreadgroups:MTLSizeMake(numBlocks1, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
  }

  void encodeForceEvaluation(id<MTLComputeCommandEncoder> enc,
                             const MetalSimParams& simParams,
                             const bool isOrthogonal,
                             const bool assumeBoxLargeEnough,
                             const bool computeStress,
                             const bool hasNoise)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const uint32_t nAtoms = simParams.numAtoms;
    const uint32_t numTgs = (nAtoms + kThreadgroupSize - 1u) / kThreadgroupSize;

    // 1. Bond forces (also initializes forces[i] for all atoms)
    [enc setComputePipelineState:ctx.getBondForcesPipe(isOrthogonal,
                                                       computeStress,
                                                       assumeBoxLargeEnough)];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufImageFlags offset:0 atIndex:1];
    [enc setBuffer:this->bufAtomBondOffsets offset:0 atIndex:2];
    [enc setBuffer:this->bufBondAdjPartner offset:0 atIndex:3];
    [enc setBuffer:this->bufBondAdjOffset offset:0 atIndex:4];
    [enc setBuffer:this->bufForces offset:0 atIndex:5];
    [enc setBuffer:this->bufPartialStressBond offset:0 atIndex:6];
    [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:7];
    [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];

    if (nAtoms <= 1u) {
      [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
      return;
    }

    // 2. Cell list construction + spatial sorting
    const uint32_t nClear = simParams.totalCells + 1u;
    [enc setComputePipelineState:ctx.getClearCellsPipe()];
    [enc setBuffer:this->bufCellCounts offset:0 atIndex:0];
    [enc setBytes:&nClear length:sizeof(uint32_t) atIndex:1];
    [enc dispatchThreads:MTLSizeMake(nClear, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(nClear, kThreadgroupSize), 1, 1)];
    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

    [enc setComputePipelineState:ctx.getCountCellsPipe()];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufCellCounts offset:0 atIndex:1];
    [enc setBuffer:this->bufAtomCellCoords offset:0 atIndex:2];
    [enc setBuffer:this->bufAtomLocalSlot offset:0 atIndex:3];
    [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:4];
    [enc dispatchThreads:MTLSizeMake(nAtoms, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(nAtoms, kThreadgroupSize), 1, 1)];
    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

    this->encodePrefixSum(enc, nClear);

    [enc setComputePipelineState:ctx.getScatterAtomsPipe()];
    [enc setBuffer:this->bufCellOffsets offset:0 atIndex:0];
    [enc setBuffer:this->bufAtomCellCoords offset:0 atIndex:1];
    [enc setBuffer:this->bufAtomLocalSlot offset:0 atIndex:2];
    [enc setBuffer:this->bufWrappedPos offset:0 atIndex:3];
    [enc setBuffer:this->bufVel offset:0 atIndex:4];
    [enc setBuffer:this->bufSortedPos offset:0 atIndex:5];
    [enc setBuffer:this->bufSortedVel offset:0 atIndex:6];
    [enc setBuffer:this->bufSortedOrigIdx offset:0 atIndex:7];
    [enc setBuffer:this->bufSortedCellCoords offset:0 atIndex:8];
    [enc setBytes:&nAtoms length:sizeof(uint32_t) atIndex:9];
    [enc dispatchThreads:MTLSizeMake(nAtoms, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(nAtoms, kThreadgroupSize), 1, 1)];
    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];

    // 3. Pair forces
    [enc setComputePipelineState:ctx.getPairForcesPipe(
                                   isOrthogonal, computeStress, hasNoise)];
    [enc setBuffer:this->bufSortedPos offset:0 atIndex:0];
    [enc setBuffer:this->bufSortedVel offset:0 atIndex:1];
    [enc setBuffer:this->bufSortedOrigIdx offset:0 atIndex:2];
    [enc setBuffer:this->bufSortedCellCoords offset:0 atIndex:3];
    [enc setBuffer:this->bufCellOffsets offset:0 atIndex:4];
    [enc setBuffer:this->bufForces offset:0 atIndex:5];
    [enc setBuffer:this->bufPartialStressPair offset:0 atIndex:6];
    [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:7];
    [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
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
    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
  }

  void encodeVerletStep2(id<MTLComputeCommandEncoder> enc,
                         const MetalSimParams& simParams,
                         const bool computeStress)
  {
    const MetalDPDContext& ctx = MetalDPDContext::instance();
    const uint32_t nAtoms = simParams.numAtoms;
    const uint32_t numTgs = (nAtoms + kThreadgroupSize - 1u) / kThreadgroupSize;
    [enc setComputePipelineState:ctx.getVerletStep2Pipe(computeStress)];
    [enc setBuffer:this->bufVel offset:0 atIndex:0];
    [enc setBuffer:this->bufVelPlus offset:0 atIndex:1];
    [enc setBuffer:this->bufForces offset:0 atIndex:2];
    [enc setBuffer:this->bufPartialStressKin offset:0 atIndex:3];
    [enc setBytes:&simParams length:sizeof(MetalSimParams) atIndex:4];
    [enc dispatchThreadgroups:MTLSizeMake(numTgs, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(kThreadgroupSize, 1, 1)];
    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
  }

  void encodeDeformBox(id<MTLComputeCommandEncoder> enc,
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

    if (this->numActiveBondEntries > 0u) {
      const MetalDeformParams bondParams =
        buildDeformParams(oldBox, newBox, this->numActiveBondEntries);
      [enc setComputePipelineState:ctx.getDeformBondsPipe()];
      [enc setBuffer:this->bufBondAdjOffset offset:0 atIndex:0];
      [enc setBytes:&bondParams length:sizeof(MetalDeformParams) atIndex:1];
      [enc dispatchThreads:MTLSizeMake(this->numActiveBondEntries, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(this->numActiveBondEntries,
                                                   kThreadgroupSize),
                                          1,
                                          1)];
    }

    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
  }

  void commitAndWait(id<MTLCommandBuffer> cmd,
                     const std::chrono::steady_clock::time_point hostStart)
  {
    [cmd commit];
    [cmd waitUntilCompleted];
    const std::chrono::steady_clock::time_point hostEnd =
      std::chrono::steady_clock::now();

    if ([cmd status] == MTLCommandBufferStatusError) {
      NSError* err = [cmd error];
      const char* desc =
        err ? [[err localizedDescription] UTF8String] : "unknown Metal error";
      throw std::runtime_error(
        std::string("Metal DPD command buffer failed: ") + desc);
    }

    const double hostMs =
      std::chrono::duration<double, std::milli>(hostEnd - hostStart).count();
    this->profileTimings.hostSyncMs += hostMs;
    const CFTimeInterval gpuStart = [cmd GPUStartTime];
    const CFTimeInterval gpuEnd = [cmd GPUEndTime];
    if (gpuEnd > gpuStart) {
      this->profileTimings.gpuKernelMs += (gpuEnd - gpuStart) * 1000.0;
    }
  }

  MetalDPDStepResult collectStepResult(const double volume,
                                       const bool includeKinetic) const
  {
    MetalDPDStepResult res;
    if (this->numAtoms == 0u) {
      return res;
    }
    const uint32_t numTgs =
      (this->numAtoms + kThreadgroupSize - 1u) / kThreadgroupSize;
    Eigen::Matrix3d virialStress =
      sumPartialStress(this->bufPartialStressBond, numTgs, volume);
    if (this->numAtoms > 1u) {
      virialStress +=
        sumPartialStress(this->bufPartialStressPair, numTgs, volume);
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
    this->impl->numActiveBondEntries = 0u;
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
  const double* const vData = velocities.data();
  const double* const vpData = velocitiesPlus.data();
  const double* const fData = forces.data();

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
    velPtr[i] = simd_make_float4(static_cast<float>(vData[base + 0]),
                                 static_cast<float>(vData[base + 1]),
                                 static_cast<float>(vData[base + 2]),
                                 0.0f);
    vpPtr[i] = simd_make_float4(static_cast<float>(vpData[base + 0]),
                                static_cast<float>(vpData[base + 1]),
                                static_cast<float>(vpData[base + 2]),
                                0.0f);
    fPtr[i] = simd_make_float4(static_cast<float>(fData[base + 0]),
                               static_cast<float>(fData[base + 1]),
                               static_cast<float>(fData[base + 2]),
                               0.0f);
  }
}

void
MetalDPDBackend::uploadTopology(const int numAtoms,
                                const Eigen::ArrayXi& bondPartnersA,
                                const Eigen::ArrayXi& bondPartnersB,
                                const Eigen::VectorXd& bondBoxOffsets,
                                const Eigen::ArrayXd& bondDuplicationPenalty)
{
  INVALIDARG_EXP_IFN(numAtoms >= 0, "numAtoms must be non-negative.");
  const Eigen::Index totalBonds = bondPartnersA.size();
  INVALIDARG_EXP_IFN(bondPartnersB.size() == totalBonds,
                     "bondPartnersA and bondPartnersB must have equal size.");
  INVALIDARG_EXP_IFN(bondBoxOffsets.size() == 3 * totalBonds,
                     "bondBoxOffsets must have size 3 * numBonds.");
  INVALIDARG_EXP_IFN(bondDuplicationPenalty.size() == 3 * totalBonds,
                     "bondDuplicationPenalty must have size 3 * numBonds.");

  const size_t nAtomsU = static_cast<size_t>(numAtoms);
  this->impl->topologyNumAtoms = static_cast<uint32_t>(numAtoms);

  if (numAtoms == 0) {
    INVALIDARG_EXP_IFN(totalBonds == 0,
                       "Cannot upload bonds when numAtoms == 0.");
    this->impl->numActiveBondEntries = 0u;
    return;
  }

  this->impl->ensureAtomBuffers(nAtomsU);

  std::vector<uint32_t> degrees(nAtomsU, 0u);
  std::vector<uint8_t> activeFlags(static_cast<size_t>(totalBonds), 0u);

  for (Eigen::Index e = 0; e < totalBonds; ++e) {
    const int a = bondPartnersA[e];
    const int b = bondPartnersB[e];
    INVALIDARG_EXP_IFN(a >= 0 && a < numAtoms,
                       "bondPartnersA index out of range.");
    INVALIDARG_EXP_IFN(b >= 0 && b < numAtoms,
                       "bondPartnersB index out of range.");

    const Eigen::Index base = 3 * e;
    const bool active = (bondDuplicationPenalty[base + 0] != 0.0) ||
                        (bondDuplicationPenalty[base + 1] != 0.0) ||
                        (bondDuplicationPenalty[base + 2] != 0.0);
    if (active) {
      activeFlags[static_cast<size_t>(e)] = 1u;
      degrees[static_cast<size_t>(a)] += 1u;
      degrees[static_cast<size_t>(b)] += 1u;
    }
  }

  uint32_t* const offsetsPtr =
    static_cast<uint32_t*>([this->impl->bufAtomBondOffsets contents]);
  offsetsPtr[0] = 0u;
  for (size_t i = 0; i < nAtomsU; ++i) {
    offsetsPtr[i + 1] = offsetsPtr[i] + degrees[i];
  }
  const uint32_t totalEntries = offsetsPtr[nAtomsU];
  this->impl->numActiveBondEntries = totalEntries;

  if (totalEntries == 0u) {
    return;
  }

  this->impl->ensureBondAdjBuffers(static_cast<size_t>(totalEntries));
  uint32_t* const partnerPtr =
    static_cast<uint32_t*>([this->impl->bufBondAdjPartner contents]);
  simd_float4* const offsetPtr =
    static_cast<simd_float4*>([this->impl->bufBondAdjOffset contents]);

  std::vector<uint32_t> cursor(offsetsPtr, offsetsPtr + nAtomsU);
  for (Eigen::Index e = 0; e < totalBonds; ++e) {
    if (activeFlags[static_cast<size_t>(e)] == 0u) {
      continue;
    }
    const size_t a = static_cast<size_t>(bondPartnersA[e]);
    const size_t b = static_cast<size_t>(bondPartnersB[e]);
    const Eigen::Index base = 3 * e;
    const float ox = static_cast<float>(bondBoxOffsets[base + 0]);
    const float oy = static_cast<float>(bondBoxOffsets[base + 1]);
    const float oz = static_cast<float>(bondBoxOffsets[base + 2]);

    const uint32_t posA = cursor[a]++;
    partnerPtr[posA] = static_cast<uint32_t>(b);
    offsetPtr[posA] = simd_make_float4(ox, oy, oz, 0.0f);

    const uint32_t posB = cursor[b]++;
    partnerPtr[posB] = static_cast<uint32_t>(a);
    offsetPtr[posB] = simd_make_float4(-ox, -oy, -oz, 0.0f);
  }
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
  const uint64_t stepForRng = this->impl->stepCounter;
  if (hasNoise) {
    this->impl->stepCounter += 1;
  }

  const MetalSimParams simParams = buildSimParams(this->impl->currentBox,
                                                  params,
                                                  this->impl->numAtoms,
                                                  stepForRng,
                                                  this->impl->seed0,
                                                  this->impl->seed1);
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
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

    this->impl->encodeForceEvaluation(enc,
                                      simParams,
                                      isOrthogonal,
                                      params.assumeBoxLargeEnough,
                                      computeStress,
                                      hasNoise);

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
                                            this->impl->stepCounter,
                                            this->impl->seed0,
                                            this->impl->seed1);
  if (this->impl->numAtoms > 1u) {
    this->impl->ensureCellAndSortBuffers(
      static_cast<size_t>(this->impl->numAtoms),
      static_cast<size_t>(simParams.totalCells));
  }

  id<MTLCommandQueue> queue = MetalDPDContext::instance().getQueue();

  for (int batchStart = 0; batchStart < numSteps;
       batchStart += kMaxStepsPerCommandBuffer) {
    const int batchCount =
      std::min(kMaxStepsPerCommandBuffer, numSteps - batchStart);

    @autoreleasepool {
      const std::chrono::steady_clock::time_point hostStart =
        std::chrono::steady_clock::now();
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

      for (int s = 0; s < batchCount; ++s) {
        const int globalStep = batchStart + s;
        const bool isFinalStep = (globalStep == numSteps - 1);
        const bool computeStats = computeFinalStressAndTemp && isFinalStep;

        const uint64_t stepForRng = this->impl->stepCounter;
        if (hasNoise) {
          this->impl->stepCounter += 1;
        }
        simParams.stepLo = static_cast<uint32_t>(stepForRng & 0xFFFFFFFFULL);
        simParams.stepHi =
          static_cast<uint32_t>((stepForRng >> 32) & 0xFFFFFFFFULL);

        this->impl->encodeVerletStep1(enc, simParams, isOrthogonal);
        this->impl->encodeForceEvaluation(enc,
                                          simParams,
                                          isOrthogonal,
                                          params.assumeBoxLargeEnough,
                                          computeStats,
                                          hasNoise);
        this->impl->encodeVerletStep2(enc, simParams, computeStats);
      }

      [enc endEncoding];
      this->impl->commitAndWait(cmd, hostStart);
    }
  }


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

  for (int batchStart = 0; batchStart < numSteps;
       batchStart += kMaxStepsPerCommandBuffer) {
    const int batchCount =
      std::min(kMaxStepsPerCommandBuffer, numSteps - batchStart);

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

      const uint64_t stepForRng = this->impl->stepCounter;
      if (hasNoise) {
        this->impl->stepCounter += 1;
      }

      const MetalSimParams pParams = buildSimParams(prevBox,
                                                    params,
                                                    this->impl->numAtoms,
                                                    stepForRng,
                                                    this->impl->seed0,
                                                    this->impl->seed1);
      const MetalSimParams nParams = buildSimParams(nextBox,
                                                    params,
                                                    this->impl->numAtoms,
                                                    stepForRng,
                                                    this->impl->seed0,
                                                    this->impl->seed1);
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
      const std::chrono::steady_clock::time_point hostStart =
        std::chrono::steady_clock::now();
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

      pylimer_tools::entities::Box stepOldBox = this->impl->currentBox;
      for (int s = 0; s < batchCount; ++s) {
        const size_t sIdx = static_cast<size_t>(s);
        const int globalLocalStep = batchStart + s;
        const bool isFinalStep = (globalLocalStep == numSteps - 1);
        const bool computeStats = computeFinalStressAndTemp && isFinalStep;

        const pylimer_tools::entities::Box& stepNewBox = chunkNextBoxes[sIdx];
        const bool oldOrtho = stepOldBox.isOrthogonal();
        const bool newOrtho = stepNewBox.isOrthogonal();

        this->impl->encodeVerletStep1(enc, chunkPrevSimParams[sIdx], oldOrtho);
        this->impl->encodeDeformBox(enc, stepOldBox, stepNewBox);
        this->impl->encodeForceEvaluation(enc,
                                          chunkNextSimParams[sIdx],
                                          newOrtho,
                                          params.assumeBoxLargeEnough,
                                          computeStats,
                                          hasNoise);
        this->impl->encodeVerletStep2(
          enc, chunkNextSimParams[sIdx], computeStats);

        stepOldBox = stepNewBox;
      }

      [enc endEncoding];
      this->impl->commitAndWait(cmd, hostStart);
    }

    this->impl->currentBox = prevBox;
  }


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
    const simd_float4* const src =
      static_cast<const simd_float4*>([buffer contents]);
    double* const dst = out.data();
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nAtoms > 16384)
#endif
    for (Eigen::Index i = 0; i < nAtoms; ++i) {
      const simd_float4 v = src[i];
      dst[3 * i + 0] = static_cast<double>(v.x);
      dst[3 * i + 1] = static_cast<double>(v.y);
      dst[3 * i + 2] = static_cast<double>(v.z);
    }
  }
} // namespace

void
MetalDPDBackend::downloadVelocitiesAndForces(
  Eigen::VectorXd& velocities,
  Eigen::VectorXd& velocitiesPlus,
  Eigen::VectorXd& forces) const
{
  const Eigen::Index nAtomsIdx =
    static_cast<Eigen::Index>(this->impl->numAtoms);
  copyFloat4BufferToVector(this->impl->bufVel, nAtomsIdx, velocities);
  copyFloat4BufferToVector(this->impl->bufVelPlus, nAtomsIdx, velocitiesPlus);
  copyFloat4BufferToVector(this->impl->bufForces, nAtomsIdx, forces);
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

  const simd_float4* const wpPtr =
    static_cast<const simd_float4*>([this->impl->bufWrappedPos contents]);
  const simd_int4* const imgPtr =
    static_cast<const simd_int4*>([this->impl->bufImageFlags contents]);
  const Eigen::Matrix3d& H = box.getCellMatrix();
  double* const cData = coordinates.data();

#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nAtomsIdx > 16384)
#endif
  for (Eigen::Index i = 0; i < nAtomsIdx; ++i) {
    const Eigen::Index base = 3 * i;
    const simd_float4 w = wpPtr[i];
    const simd_int4 n = imgPtr[i];
    const Eigen::Vector3d wVec(static_cast<double>(w.x),
                               static_cast<double>(w.y),
                               static_cast<double>(w.z));
    const Eigen::Vector3d nVec(static_cast<double>(n.x),
                               static_cast<double>(n.y),
                               static_cast<double>(n.z));
    const Eigen::Vector3d u = wVec + H * nVec;
    cData[base + 0] = u[0];
    cData[base + 1] = u[1];
    cData[base + 2] = u[2];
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
