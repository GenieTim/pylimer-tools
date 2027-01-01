#include "MetalDPDBackend.h"
#include "../utils/MetalContext.h"
#include "../utils/PeriodicGridUtils.h"
#include "../utils/utilityMacros.h"
#include "MetalDPDShaders.h"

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
        NSString* source =
          [NSString stringWithUTF8String:detail::metalDPDShaders];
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
