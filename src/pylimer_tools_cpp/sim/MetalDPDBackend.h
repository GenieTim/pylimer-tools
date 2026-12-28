#pragma once

#include "../entities/Box.h"
#include <Eigen/Dense>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace pylimer_tools::sim::dpd {

bool
isMetalDPDAvailable();

/**
 * @brief Maximum number of cells of the GPU cell grid for a system size.
 *
 * Scales with the number of atoms, so that the cells do not become coarser
 * than the cut-off in large systems, up to 2^27 - 1 cells, which bounds
 * the memory use.
 */
[[nodiscard]] size_t
metalGridCellCap(size_t numAtoms) noexcept;

struct MetalDPDForceParams
{
  double A = 25.0;
  double gamma = 4.5;
  double sigma = 3.0;
  double k = 2.0;
  double dt = 0.06;
  double lambda = 0.65;
  double cutoff = 1.0;
  /** Rest length of the covalent bonds (slip-springs always use 0). */
  double bondRestLength = 0.0;
  /** Whether only the conservative pair forces enter the virial stress. */
  bool conservativeVirialOnly = false;
  bool assumeBoxLargeEnough = false;
};

struct MetalDPDStepResult
{
  Eigen::Matrix3d stressTensor = Eigen::Matrix3d::Zero();
  double virialPressure = 0.0;
  double temperature = 0.0;
};

struct MetalDPDProfileTimings
{
  double gpuKernelMs = 0.0;
  double hostSyncMs = 0.0;
};

class MetalDPDBackend
{
public:
  MetalDPDBackend();
  ~MetalDPDBackend();
  MetalDPDBackend(const MetalDPDBackend&) = delete;
  MetalDPDBackend& operator=(const MetalDPDBackend&) = delete;
  MetalDPDBackend(MetalDPDBackend&&) = delete;
  MetalDPDBackend& operator=(MetalDPDBackend&&) = delete;

  void seed(uint64_t seedHash, uint64_t initialStepCounter);
  uint64_t getStepCounter() const;

  void uploadState(const Eigen::VectorXd& coordinates,
                   const Eigen::VectorXd& velocities,
                   const Eigen::VectorXd& velocitiesPlus,
                   const Eigen::VectorXd& forces,
                   const pylimer_tools::entities::Box& box);

  void uploadCovalentTopology(int numAtoms,
                              int numCovalentBonds,
                              const Eigen::ArrayXi& bondPartnersA,
                              const Eigen::ArrayXi& bondPartnersB,
                              const Eigen::VectorXd& bondBoxOffsets,
                              const pylimer_tools::entities::Box& box);

  void uploadSlipSprings(int numAtoms,
                         int numCovalentBonds,
                         int numSlipSprings,
                         const Eigen::ArrayXi& bondPartnersA,
                         const Eigen::ArrayXi& bondPartnersB,
                         const Eigen::VectorXd& bondBoxOffsets,
                         const std::vector<uint8_t>& slipSpringActive,
                         const pylimer_tools::entities::Box& box);

  /**
   * @brief Upload per-type pair repulsions a_ij.
   *
   * @param atomTypeIdx Compact type index (into @p table) of each atom
   * @param table Symmetric nTypes x nTypes repulsion table; an empty table
   * disables the lookup, so that MetalDPDForceParams::A applies to all pairs
   */
  void uploadPairRepulsion(const std::vector<int>& atomTypeIdx,
                           const Eigen::MatrixXd& table);

  MetalDPDStepResult computeForcesOnly(const MetalDPDForceParams& params,
                                       bool computeStress);

  MetalDPDStepResult runBatchedSteps(int numSteps,
                                     const MetalDPDForceParams& params,
                                     bool computeFinalStressAndTemp);

  MetalDPDStepResult runDeformingSteps(
    int numSteps,
    long int startStep,
    long int totalSteps,
    const pylimer_tools::entities::Box& originalBox,
    const pylimer_tools::entities::Box& targetBox,
    const MetalDPDForceParams& params,
    bool computeFinalStressAndTemp);

  void downloadVelocitiesAndForces(Eigen::VectorXd& velocities,
                                   Eigen::VectorXd& velocitiesPlus,
                                   Eigen::VectorXd& forces) const;

  /** Add to the forces on the GPU, e.g. after a change of the slip-springs. */
  void addToForces(const Eigen::VectorXd& forceDelta);

  /** Add sparse per-atom force deltas directly into the GPU forces buffer. */
  void addSparseForceDeltas(const std::vector<uint32_t>& indices,
                            const std::vector<Eigen::Vector3d>& deltas);

  void downloadForcesOnly(Eigen::VectorXd& forces) const;

  void downloadCoordinatesOnly(Eigen::VectorXd& coordinates,
                               const pylimer_tools::entities::Box& box) const;

  void resetProfileTimings();
  MetalDPDProfileTimings getProfileTimings() const;

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};

} // namespace pylimer_tools::sim::dpd
