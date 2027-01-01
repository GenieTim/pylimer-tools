#ifndef METAL_DPD_SHADERS_H
#define METAL_DPD_SHADERS_H

namespace pylimer_tools::sim::dpd::detail {

/** @brief Source of the compute kernels of the MetalDPDBackend. */
inline constexpr const char* metalDPDShaders = R"(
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

} // namespace pylimer_tools::sim::dpd::detail

#endif // METAL_DPD_SHADERS_H
