#ifndef DPD_SIMULATOR_H
#define DPD_SIMULATOR_H

#include "../entities/Atom.h"
#include "../entities/EigenNeighbourList.h"
#include "../entities/Universe.h"
#include "../sim/OutputSupportingSimulation.h"
#include "../utils/ExtraEigenTypes.h"
#include "../utils/PerformanceTimer.h"
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#ifdef CEREALIZABLE
#include "../entities/UniverseSerialization.h"
#include <cereal/access.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/utility.hpp>
#endif
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <span>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::sim {

namespace dpd {

  enum class DPDPerformanceSections : size_t
  {
    TIME_STEPPING = 0,
    FORCES,
    PAIR_FORCE,
    BOND_FORCE,
    OUTPUT,
    SHIFT,
    RELOCATION,
    MODIFY,
    NUM_PERFORMANCE_SECTIONS
  };

  constexpr unsigned int sectionIdx(const DPDPerformanceSections section)
  {
    return static_cast<unsigned int>(section);
  }

  inline constexpr std::array<
    std::string_view,
    static_cast<size_t>(DPDPerformanceSections::NUM_PERFORMANCE_SECTIONS)>
    DPDPerformanceSectionNames = { "Time-Stepping", "Forces", "Pair-Forces",
                                   "Bond-Forces",   "Output", "Shift",
                                   "Relocation",    "Modify" };

  /**
   * @brief Compute backend for DPD force evaluation and integration.
   */
  enum class DPDBackend : int
  {
    CPU = 0,
    METAL = 1,
    AUTO = 2
  };

  /**
   * @brief How a slip-spring shift move that would place both slip-spring
   * ends on the same bead is treated.
   */
  enum class SlipSpringCollapseHandling : int
  {
    /** Re-create the slip-spring between a random eligible bead pair, as
     * described by Langeloth et al. (2013). */
    RELOCATE_RANDOMLY = 0,
    /** Reject (discard) the move, as described by Schneider et al. (2021). */
    REJECT = 1
  };

  /**
   * @brief Acceptance rule of the slip-spring relocation move.
   *
   * A relocation proposes the pair (e, p), with e uniform among the N_e chain
   * ends and p uniform among the n(e) admissible beads within the slip-spring
   * creation shell around e, independent of the current pair. The probability
   * to propose a pair is thus q(a, b) = 1 / N_e * (1 / n(a) + 1 / n(b)), where
   * each term requires that end to be a chain end, and q = 0 for a pair outside
   * the shell. Detailed balance with respect to exp(-U / k_B T) requires the
   * acceptance probability min(1, exp(-dU / k_B T) * q(old) / q(new)).
   */
  enum class SlipSpringRelocationAcceptance : int
  {
    /** Include the ratio q(old) / q(new), i.e., obey detailed balance. */
    METROPOLIS_HASTINGS = 0,
    /** Omit the ratio, as in the published procedures of Langeloth et al.
     * (2013) and Schneider et al. (2021). Slip-springs outside of the creation
     * shell can then relocate into it, but never the other way around. */
    METROPOLIS = 1
  };

  /**
   * @brief Which slip-springs exert a force if several bonds connect the same
   * two beads. The slip-spring Monte Carlo moves always use the energy of the
   * slip-spring.
   */
  enum class SlipSpringRedundancyHandling : int
  {
    /** A slip-spring parallel to a covalent bond or to another slip-spring
     * exerts no force, as described by Schneider et al. (2021). */
    NO_FORCE = 0,
    /** Every slip-spring exerts its force, as in Langeloth et al. (2013) and
     * Masubuchi et al. (2016). The beads and the slip-springs then sample the
     * same energy. */
    FULL_FORCE = 1
  };

  /**
   * @brief Which beads of a network slip-springs stay away from.
   *
   * Beads of the crosslinker type and beads with more than two covalent bonds
   * never admit a slip-spring end.
   */
  enum class SlipSpringCrosslinkHandling : int
  {
    /** Exclude the beads above only. A chain end that was linked to another
     * chain has two bonds, i.e., slip-springs may sit on it, and pass it. */
    EXCLUDE_BRANCH_POINTS = 0,
    /** Also exclude both beads of each bond formed since the construction of
     * the simulator, and never move along these bonds, as described by
     * Schneider et al. (2021). */
    EXCLUDE_CROSSLINKED_BEADS = 1
  };

  /**
   * @brief The ensemble and kinetics of the slip-springs.
   */
  enum class SlipSpringEnsemble : int
  {
    /** Fixed number of slip-springs, with Metropolis relocation and shift
     * sweeps (Langeloth et al., 2013). */
    CANONICAL = 0,
    /** Fluctuating number of slip-springs at a given fugacity: Glauber hops
     * along the chains, creation and destruction at the chain ends (Uneyama &
     * Masubuchi, 2012; Masubuchi et al., 2016). Both ends may be on the same
     * bead. */
    GRAND_CANONICAL = 1
  };

  /**
   * @brief The time integration scheme.
   */
  enum class DPDIntegrator : int
  {
    /** Modified velocity-Verlet scheme with parameter lambda (Groot & Warren,
     * 1997). */
    GROOT_WARREN = 0,
    /** Velocity-Verlet that re-evaluates the dissipative forces with the
     * velocities at the end of each step (DPD-VV, Besold et al., 2000). Lambda
     * is not used. */
    DPD_VV = 1
  };

  /**
   * @brief The distribution of the random pair forces (zero mean, unit
   * variance).
   */
  enum class RandomForceDistribution : int
  {
    /** As used by Groot & Warren (1997). */
    UNIFORM = 0,
    /** As used by e.g. Nikunen et al. (2007). */
    GAUSSIAN = 1
  };

  /**
   * @brief How the Verlet neighbour-list skin distance is chosen.
   */
  enum class VerletSkinMode : int
  {
    /** Automatically choose a Verlet skin when the timestep is small enough
     * that pair caching pays off, and use direct half-shell traversal
     * otherwise. */
    AUTO = 0,
    /** Use the explicit skin distance supplied via configVerletSkin(). */
    FIXED = 1
  };

  /**
   * @brief Which pair forces enter the virial stress tensor and pressure.
   */
  enum class PairVirialContribution : int
  {
    /** Conservative, dissipative and random pair forces. */
    ALL_PAIR_FORCES = 0,
    /** Conservative pair forces only, as used by Groot & Warren (1997) for
     * the equation of state. Bond and kinetic contributions are kept. */
    CONSERVATIVE_ONLY = 1
  };

  class MetalDPDBackend;
  struct MetalDPDForceParams;

  using DPDPerformanceTimer =
    pylimer_tools::utils::PerformanceTimer<static_cast<size_t>(
      DPDPerformanceSections::NUM_PERFORMANCE_SECTIONS)>;

  /**
   * @brief Owning handle to the (optional) Metal backend of a DPDSimulator.
   *
   * Copying yields an empty handle, so that copies of a simulator never share
   * GPU resources; moving transfers ownership.
   */
  struct MetalBackendHandle
  {
    std::unique_ptr<MetalDPDBackend> ptr;

    MetalBackendHandle();
    ~MetalBackendHandle();
    MetalBackendHandle(const MetalBackendHandle& other) noexcept;
    MetalBackendHandle& operator=(const MetalBackendHandle& other) noexcept;
    MetalBackendHandle(MetalBackendHandle&& other) noexcept;
    MetalBackendHandle& operator=(MetalBackendHandle&& other) noexcept;

    MetalDPDBackend* operator->() const { return this->ptr.get(); }
    explicit operator bool() const { return this->ptr != nullptr; }
  };

  class DPDSimulator : public pylimer_tools::sim::OutputSupportingSimulation
  {

  private:
    DPDSimulator() {}; // not exposed to users, only used by Cereal

#ifdef CEREALIZABLE
    friend class cereal::access;
#endif

    ////////////////////////////////////////////////////////////////
    // configuration
    bool allowRelocationInNetwork = false;
    bool assumeBoxLargeEnough = false;
    bool doDeformation = false;
    bool is2D = false;
    bool shiftOneAtATime = false;
    bool shiftPossibilityEmpty = true;
    double A = 25.;
    // per atom-type pair overrides of A, keyed with first <= second
    std::map<std::pair<int, int>, double> pairAOverrides;
    double bondRestLength = 0.;
    bool allowIntramolecularBondFormation = true;
    SlipSpringCollapseHandling slipSpringCollapseHandling =
      SlipSpringCollapseHandling::RELOCATE_RANDOMLY;
    SlipSpringRelocationAcceptance slipSpringRelocationAcceptance =
      SlipSpringRelocationAcceptance::METROPOLIS_HASTINGS;
    SlipSpringRedundancyHandling slipSpringRedundancyHandling =
      SlipSpringRedundancyHandling::NO_FORCE;
    SlipSpringCrosslinkHandling slipSpringCrosslinkHandling =
      SlipSpringCrosslinkHandling::EXCLUDE_BRANCH_POINTS;
    SlipSpringEnsemble slipSpringEnsemble = SlipSpringEnsemble::CANONICAL;
    double slipSpringFugacity = 0.0;
    double slipSpringHopProbability = 0.06;
    DPDIntegrator integrator = DPDIntegrator::GROOT_WARREN;
    RandomForceDistribution randomForceDistribution =
      RandomForceDistribution::UNIFORM;
    bool printTimings = false;
    PairVirialContribution pairVirialContribution =
      PairVirialContribution::ALL_PAIR_FORCES;
    double dt = 0.06;
    double gamma = 0.5 * 3. * 3.;
    double highCutoff = 2.0;
    double k = 2.;
    double lambda = 0.65;
    double lowCutoff = 0.5;
    double sigma = 3.;
    int crossLinkerType = 2;
    int slipspringBondType = 9;
    long int nStepsDPD = 500;
    long int nStepsMC = 500;

    ////////////////////////////////////////////////////////////////
    // simulation state
    long int currentStep = 0;
    double currentTime = 0.;
    long int numShifts = 0;
    long int numRelocations = 0;
    Eigen::VectorXd currentVelocitiesPlus;
    Eigen::VectorXd currentVelocities;
    Eigen::VectorXd currentForces;
    // whether currentForces no longer belong to the current parameters, bonds
    // and coordinates, and must be re-evaluated before the next step
    bool forcesDirty = true;
    Eigen::Matrix3d currentStressTensor = Eigen::Matrix3d::Zero();

    ////////////////////////////////////////////////////////////////
    // state of bond formation
    int bondsToForm = 0;
    std::unordered_map<int, int> maxBondsPerType;
    double bondFormationDistance = 1.1;
    int formBondsEvery = 50;
    int atomTypeBondFormationFrom = 1;
    int atomTypeBondFormationTo = 2;

    ////////////////////////////////////////////////////////////////
    // randomness
    std::string currentSeedString = "";
    std::mt19937 e2;
    std::vector<std::mt19937> threadRNGs;
    std::uniform_real_distribution<double> uniform_rand_mean0std1;
    std::uniform_real_distribution<double> uniform_rand_between_0_1;
    int numOmpThreads = 0;

    ////////////////////////////////////////////////////////////////
    // universe structure
    int numAtoms = 0;
    int numBonds = 0;
    // covalent bonds at construction; later ones are appended, i.e., have
    // larger indices, and count as crosslinks
    int numInitialBonds = 0;
    int numSlipSprings = 0;
    pylimer_tools::entities::Box box;
    pylimer_tools::entities::Box deformationTargetBox;

    // atoms
    Eigen::VectorXd coordinates;
    Eigen::ArrayXi idxFunctionalities;
    std::vector<int> atomTypes;
    std::vector<long int> atomIds;
    // the relocation targets, in the order in which candidates are drawn
    std::vector<size_t> chainEndIndices;
    // derived: position of each atom in chainEndIndices, or -1
    std::vector<int32_t> chainEndPosition;
    // derived: the beads isSlipSpringAnchorCandidate() holds for, ascending
    std::vector<size_t> anchorCandidates;
    bool anchorCandidatesValid = false;
    // connected components of the covalent bonds at construction, used to
    // optionally forbid intramolecular bond formation
    std::vector<int> initialMoleculeIdx;
    // derived (not serialized), only built once overrides are set: the sorted
    // atom types, the compact type index per atom, and the symmetric repulsion
    // table over the compact indices (empty without overrides)
    std::vector<int> uniqueAtomTypes;
    std::vector<int> compactAtomTypeIdx;
    Eigen::MatrixXd pairATable;
    // bonds
    Eigen::ArrayXi bondPartnersA;
    Eigen::ArrayXi bondPartnersB;
    Eigen::ArrayXi bondTypes;
    // per slip-spring: 0 if another bond already connects the same two beads
    std::vector<uint8_t> slipSpringActive;
    Eigen::VectorXd bondBoxOffsets;
    // mapping between atoms and bonds
    // Covalent bonds CSR (sorted ascending per atom)
    std::vector<uint32_t> covalentBondOffsets; // size numAtoms + 1
    std::vector<uint32_t> covalentBondIndices; // size 2 * numBonds
    // Slip-spring flat intrusive doubly-linked half-edge lists (sorted
    // ascending by half-edge index he, where s = he / 2 is the 0-based
    // slip-spring index and bondIdx = numBonds + s)
    std::vector<int32_t> slipHead; // size numAtoms, -1 = empty
    std::vector<int32_t> slipNext; // size 2 * numSlipSprings, -1 = end
    std::vector<int32_t> slipPrev; // size 2 * numSlipSprings, -1 = start

    pylimer_tools::entities::EigenNeighbourList neighbourlist;

    // Verlet skin list & 3D block-colouring state (derived, except
    // verletSkin/verletSkinMode)
    struct CellBlock
    {
      size_t x0 = 0;
      size_t x1 = 0;
      size_t y0 = 0;
      size_t y1 = 0;
      size_t z0 = 0;
      size_t z1 = 0;
    };

    double verletSkin = 0.0;
    VerletSkinMode verletSkinMode = VerletSkinMode::AUTO;
    bool verletValid = false;
    bool neighbourlistDirty = false;
    double verletCutoff = 0.0;
    double verletSkinBuilt = 0.0;
    int verletColorThreads = 0;
    pylimer_tools::entities::Box verletBox;
    Eigen::VectorXd verletRefCoords;
    size_t verletRebuildCount = 0;
    std::vector<int> sortedToOrig;
    std::vector<size_t> verletCellOffsets;
    std::vector<uint64_t> verletPairOffsets;
    std::vector<int32_t> verletPairPartners;
    Eigen::Array3li verletGridDims = Eigen::Array3li::Zero();
    Eigen::Array3li verletHalfSpan = Eigen::Array3li::Zero();
    std::vector<std::array<int32_t, 3>> forwardHalfShellOffsets;
    std::vector<std::vector<CellBlock>> colorGroupBlocks;
    Eigen::VectorXd sortedCoords;
    Eigen::VectorXd sortedVels;
    Eigen::VectorXd sortedForces;
    std::vector<int> sortedCompactTypeIdx;

    ////////////////////////////////////////////////////////////////
    // compute backend
    DPDBackend backend = DPDBackend::CPU;
    MetalBackendHandle metalBackend;
    uint64_t metalStepCounter = 0;
    bool metalStateDirty = true;
    bool metalCovalentTopologyDirty = true;
    bool metalSlipSpringTopologyDirty = true;
    bool metalPairTableDirty = true;
    bool metalHasAuthoritativeState = false;
    double lastMetalTemperature = 0.0;
    // Reusable scratch for O(numSlipSprings) sparse GPU force deltas
    std::vector<uint32_t> slipDeltaStamp;
    uint32_t slipDeltaCurrentStamp = 0;
    std::vector<uint32_t> slipDeltaSlot;
    std::vector<uint32_t> slipDeltaIndices;
    std::vector<Eigen::Vector3d> slipDeltaValues;
    static constexpr int kMetalAutoMinAtoms = 1000;

    void markMetalTopologyDirty()
    {
      this->metalCovalentTopologyDirty = true;
      this->metalSlipSpringTopologyDirty = true;
    }
    /** Covalent bonds precede slip-springs in the shared bond arrays, so a
     * covalent change also shifts the slip-spring indices. */
    void markMetalCovalentTopologyDirty()
    {
      this->metalCovalentTopologyDirty = true;
      if (this->numSlipSprings > 0) {
        this->metalSlipSpringTopologyDirty = true;
      }
    }

    /** Which bonds an operation covers. */
    enum class BondRange
    {
      ALL,
      SLIP_SPRINGS
    };

    /** Assign a parameter that the forces depend on. */
    void setForceParameter(double& parameter, const double newValue)
    {
      if (parameter != newValue) {
        parameter = newValue;
        this->forcesDirty = true;
      }
    }

    /**
     * @brief Add the bond forces, times @p scale, to @p forces.
     *
     * The result does not depend on the number of threads.
     *
     * @return The unscaled virial sum over the bonds (not divided by the
     * volume), negative for bonds under tension
     */
    Eigen::Matrix3d addBondForces(Eigen::VectorXd& forces,
                                  const Eigen::VectorXd& coords,
                                  const double scale,
                                  const BondRange range) const;

    /** Sum of the outer products v v^T of the current velocities. */
    Eigen::Matrix3d computeKineticVirial() const;

    /**
     * @brief Apply a change to the bonds at fixed coordinates, and exchange
     * their contribution to the current forces.
     *
     * The pair forces are kept, including their random part. Re-evaluating them
     * instead would give the two half-kicks around the change independent
     * noise, i.e., less noise than the thermostat needs, which cools the system
     * if the bonds change often.
     *
     * @param affected The bonds that @p change adds or modifies
     */
    void changeBonds(const BondRange affected,
                     const std::function<void()>& change);

    void ensureMetalBackendCreated();
    void uploadMetalTopologyIfDirty();
    void ensureMetalBackendReady();
    MetalDPDForceParams metalForceParams(const double timeStep,
                                         const double cutoff) const;
    void syncCoordinatesFromMetalToCpu();
    void syncStateFromMetalToCpu();
    /** Download what the outputs due at @p outputStep need from Metal. */
    void syncMetalForOutput(const long int outputStep);
    void rebuildBondAdjacency();
    void rebuildCovalentCSR();
    void linkSlipHalfEdge(const size_t atomIdx, const int32_t halfEdge);
    void unlinkSlipHalfEdge(const size_t atomIdx, const int32_t halfEdge);
    [[nodiscard]] std::span<const uint32_t> covalentBondsOf(
      const size_t atomIdx) const noexcept
    {
      const uint32_t start = this->covalentBondOffsets[atomIdx];
      const uint32_t end = this->covalentBondOffsets[atomIdx + 1];
      return std::span<const uint32_t>(this->covalentBondIndices.data() + start,
                                       static_cast<size_t>(end - start));
    }
    /** The bead at the other end of a bond or slip-spring of @p atomIdx. */
    [[nodiscard]] size_t otherBondEnd(const Eigen::Index bondIdx,
                                      const size_t atomIdx) const
    {
      const int atomInt = static_cast<int>(atomIdx);
      const int partnerA = this->bondPartnersA[bondIdx];
      const int partnerB = this->bondPartnersB[bondIdx];
      assert(partnerA == atomInt || partnerB == atomInt);
      return static_cast<size_t>(partnerA == atomInt ? partnerB : partnerA);
    }
    /** Whether a bond of this bead was formed after the construction. */
    [[nodiscard]] bool hasFormedBond(const size_t atomIdx) const noexcept
    {
      const std::span<const uint32_t> bonds = this->covalentBondsOf(atomIdx);
      return !bonds.empty() &&
             bonds.back() >= static_cast<uint32_t>(this->numInitialBonds);
    }
    /** The bonds along which a slip-spring end may leave a bead. */
    [[nodiscard]] std::span<const uint32_t> slipSpringRailsOf(
      const size_t atomIdx) const;
    /** The number of equally likely outcomes of a Metropolis shift proposal,
     * including the one to stay on a chain end, if enabled. */
    [[nodiscard]] size_t numRailOutcomes(const size_t atomIdx) const
    {
      const size_t numRails = this->slipSpringRailsOf(atomIdx).size();
      return (numRails == 1 && this->shiftPossibilityEmpty) ? 2 : numRails;
    }
    /** One step of a slip-spring end to a neighbouring bead. */
    struct RailStep
    {
      size_t newPartner;
      Eigen::Vector3d deltaR;
      Eigen::Vector3d deltaOffset;
    };
    [[nodiscard]] RailStep computeRailStep(const size_t partner,
                                           const uint32_t railBond) const;
    /** The vector of a slip-spring after a step of one of its ends. */
    [[nodiscard]] Eigen::Vector3d vectorAfterStep(
      const Eigen::Vector3d& vectorNow,
      const bool moveFirstEnd,
      const RailStep& step) const;
    void applyRailStep(const size_t springIdx,
                       const bool moveFirstEnd,
                       const RailStep& step);
    void ensureNeighbourListCurrent();
    [[nodiscard]] double resolveEffectiveVerletSkin(
      const double timeStep,
      const double cutoff) const noexcept;
    void buildCellColorGroups(const int maxThreads);
    void gatherSortedCoords(const Eigen::VectorXd& coords,
                            const int maxThreads);
    /** The non-empty neighbour cells in the forward half-shell of a cell. */
    void collectForwardCells(const size_t cx,
                             const size_t cy,
                             const size_t cz,
                             std::vector<size_t>& cells) const;
    [[nodiscard]] bool needsVerletRebuild(const Eigen::VectorXd& coords,
                                          const double cutoff,
                                          const double effectiveSkin) const;
    void rebuildVerletList(const Eigen::VectorXd& coords,
                           const double cutoff,
                           const double effectiveSkin);

    void resetMetalBackendOnLoad();
    void runMCPhase(DPDPerformanceTimer& timer);
    /** Rebuild compactAtomTypeIdx and pairATable from pairAOverrides. */
    void rebuildPairATable();
    /** Label the connected components of the current covalent bonds. */
    void computeInitialMoleculeIdx();
    /** Recompute chainEndIndices for all atoms. */
    void rebuildRelocationTargets();
    /** Derive chainEndPosition from chainEndIndices. */
    void rebuildChainEndPositions();
    bool isRelocationTarget(const size_t atomIdx) const
    {
      return this->chainEndPosition[atomIdx] >= 0;
    }
    bool computeIsRelocationTarget(const size_t atomIdx) const;
    /** Indices of all atoms for which isSlipSpringAnchorCandidate() holds. */
    const std::vector<size_t>& getAnchorCandidates();
    /** Whether a slip-spring end may sit on this bead: a non-crosslinker
     * chain bead with one or two covalent bonds (excludes free solvent beads
     * and branch points), see also SlipSpringCrosslinkHandling. */
    bool isSlipSpringAnchorCandidate(const size_t atomIdx) const
    {
      const int f =
        this->idxFunctionalities[static_cast<Eigen::Index>(atomIdx)];
      return this->atomTypes[atomIdx] != this->crossLinkerType && f >= 1 &&
             f <= 2 &&
             !(this->slipSpringCrosslinkHandling ==
                 SlipSpringCrosslinkHandling::EXCLUDE_CROSSLINKED_BEADS &&
               this->hasFormedBond(atomIdx));
    }
    static constexpr bool metalSupports(
      const DPDIntegrator integrator,
      const RandomForceDistribution distribution) noexcept
    {
      return integrator == DPDIntegrator::GROOT_WARREN &&
             distribution == RandomForceDistribution::UNIFORM;
    }
    static void requireBackendSupport(
      const DPDBackend backend,
      const DPDIntegrator integrator,
      const RandomForceDistribution distribution)
    {
      INVALIDARG_EXP_IFN(
        backend != DPDBackend::METAL || metalSupports(integrator, distribution),
        "The Metal backend only supports the Groot-Warren integrator and "
        "uniformly distributed random forces.");
    }

    /**
     * @brief Add the pair forces to @p forces and their (not normalised)
     * virial to @p virial.
     *
     * With @p DissipativeOnly, only the friction for the given velocities times
     * @p velocityScale is evaluated, for the pair list of the preceding full
     * evaluation. @p velocities and @p forces may be the same vector.
     */
    template<bool DissipativeOnly>
    void accumulatePairForces(Eigen::VectorXd& forces,
                              Eigen::Matrix3d& virial,
                              const Eigen::VectorXd& velocities,
                              const double timeStep,
                              const double cutoff,
                              const double velocityScale = 1.0);

    /** Resize all arrays with one entry per bond and slip-spring. */
    void resizeBondArrays(const Eigen::Index numTotal);
    /** Resize all arrays with entries per slip-spring only. */
    void resizeSlipSpringArrays(const size_t numSlip);

    // grand-canonical slip-spring kinetics
    struct SlipSpringKineticsCounts
    {
      long int hops = 0;
      long int created = 0;
    };
    SlipSpringKineticsCounts runSlipSpringKineticsImpl(const long int nSteps,
                                                       const double kbT);
    bool attemptGlauberHop(const size_t springIdx,
                           const bool moveFirstEnd,
                           const double kbT);
    void destroySlipSpringsAtChainEnds();
    /** Remove a slip-spring (0-based among them); the last one takes its place.
     * The caller has to shrink the bond arrays afterwards. */
    void removeSlipSpring(const int slipSpringIdx);
    int createSlipSpringsAtChainEnds(const double kbT);
    /** Whether a new slip-spring between the two beads can have this vector,
     * i.e., it is not longer than the high cutoff, and to the closest periodic
     * image. */
    bool isWithinCaptureRadius(const Eigen::Vector3d& bondVector) const;
    void finishSimulationRun(const long int nSteps,
                             const bool wasInterrupted,
                             const std::function<void()>& cleanupInterrupt,
                             DPDPerformanceTimer& timer);
    /**
     * @brief Compute the maximum number of Metal DPD steps to batch before the
     * next MC phase, bond formation check, output step, or end of run.
     */
    long int computeNextMetalBatchLen(const long int step,
                                      const long int nSteps,
                                      const bool withMC) const;
    /**
     * @brief Advance the CPU simulation state by a single Velocity-Verlet
     * DPD step, updating temperature and stress tensor.
     */
    void advanceCpuStep(const long int step,
                        const long int nSteps,
                        const pylimer_tools::entities::Box& originalBox,
                        const double halfDt,
                        const double lambdaDt,
                        DPDPerformanceTimer& timer);
    /**
     * @brief Advance the Metal simulation state by `batchLen` DPD steps,
     * syncing stress and temperature back when needed.
     */
    void advanceMetalBatch(const long int step,
                           const int batchLen,
                           const long int nSteps,
                           const pylimer_tools::entities::Box& originalBox,
                           DPDPerformanceTimer& timer);

  public:
    /**
     * @brief Construct a DPD Simulator from a given Universe
     *
     * @param u The Universe containing the initial system configuration
     * @param crossLinkerType The atom type representing crosslinkers (default:
     * 2)
     * @param slipspringBondType The bond type for slip-springs (default: 9)
     * @param is2D Whether to run a 2D simulation (default: false, currently not
     * supported)
     * @param seed Random seed for reproducibility (default: empty string for
     * random seed)
     * @param assumeBoxLargeEnough Whether to assume minimum-image PBC is
     * sufficient for all bonds (default: false)
     */
    DPDSimulator(const pylimer_tools::entities::Universe& u,
                 const int crossLinkerType = 2,
                 const int slipspringBondType = 9,
                 const bool is2D = false,
                 const std::string& seed = "",
                 const bool assumeBoxLargeEnough = false);

    /**
     * @brief Run the main simulation loop with DPD and optionally Monte Carlo
     * steps
     *
     * @param nSteps Number of simulation steps to run
     * @param withMC Whether to include Monte Carlo moves during simulation
     * @param shouldInterrupt Function to check if simulation should be
     * interrupted
     * @param cleanupInterrupt Function to call when cleaning up after
     * interruption
     */
    void runSimulation(const long int nSteps,
                       const bool withMC,
                       const std::function<bool()>& shouldInterrupt,
                       const std::function<void()>& cleanupInterrupt);

    /**
     * @brief Run the simulation with default interrupt handlers
     *
     * @param nSteps Number of simulation steps to run
     * @param withMC Whether to include Monte Carlo moves during simulation
     * (default: false)
     */
    void runSimulation(const long int nSteps, const bool withMC = false)
    {
      runSimulation(nSteps, withMC, []() { return false; }, []() {});
    }

    /**
     * @brief Re-calculate forces, stress tensor and pressure from the current
     * system state
     *
     * runSimulation() does this by itself if force field parameters changed.
     * Call it to read the stress tensor of the changed system before a run.
     * This draws new random forces.
     */
    void refreshCurrentState();

    /**
     * @brief Set a new seed for the random number generator
     *
     * @param seed Random seed string (empty string for random initialization)
     */
    void reseedRandomness(const std::string& seed);

    /**
     * @brief Create a new covalent bond between two vertices
     *
     * CAUTION: This is an expensive operation involving resizing of Eigen
     * containers. Use sparingly.
     *
     * @param fromIdx Vertex index (0-based, not the atom ID) of the first bead
     * @param toIdx Vertex index (0-based, not the atom ID) of the second bead
     * @param edgeType Type identifier for the bond
     */
    void addEdge(const long int fromIdx,
                 const long int toIdx,
                 const int edgeType);

    /**
     * @brief Compute all forces and stress tensor for the current system
     * configuration
     *
     * @param forces Output vector to store computed forces (modified in-place)
     * @param stressTensor Output matrix to store computed stress tensor
     * (modified in-place)
     * @param coordinates Current particle coordinates
     * @param velocities Current particle velocities
     * @param timer Performance timer for profiling force computation
     * @param dt Time step for force computation (default: 0.06)
     * @param cutoff Cutoff distance for force interactions (default: 1.0)
     * @return The computed pressure scalar value
     */
    double computeForces(
      Eigen::VectorXd& forces,
      Eigen::Matrix3d& stressTensor,
      const Eigen::VectorXd& coordinates,
      const Eigen::VectorXd& velocities,
      pylimer_tools::utils::PerformanceTimer<static_cast<size_t>(
        DPDPerformanceSections::NUM_PERFORMANCE_SECTIONS)>& timer,
      const double timeStep = 0.06,
      const double cutoff =
        1.0); // unfortunately not const because of the random nr generator

    /**
     * @brief Compute the temperature
     *
     * @param velocities
     * @return double
     */
    static double computeTemperature(const Eigen::VectorXd& velocities);

    /**
     * @brief The vector from partner A to partner B of a bond, for the given
     * coordinates
     */
    Eigen::Vector3d computeBondVector(const Eigen::VectorXd& coords,
                                      const Eigen::Index bondIdx) const
    {
      const Eigen::Index a =
        static_cast<Eigen::Index>(this->bondPartnersA[bondIdx]);
      const Eigen::Index b =
        static_cast<Eigen::Index>(this->bondPartnersB[bondIdx]);
      Eigen::Vector3d bondVector = coords.segment<3>(3 * b) -
                                   coords.segment<3>(3 * a) +
                                   this->bondBoxOffsets.segment<3>(3 * bondIdx);
      if (this->assumeBoxLargeEnough) {
        this->box.handlePBC(bondVector);
      }
      return bondVector;
    }

    Eigen::Vector3d computeBondDistance(const int bondIdx) const
    {
      return this->computeBondVector(this->coordinates,
                                     static_cast<Eigen::Index>(bondIdx));
    }

    /**
     * @brief Compute the length of one specific bond
     *
     * @param bondIdx Index of the bond to measure
     * @return The length of the specified bond
     */
    double computeBondLength(const int bondIdx) const
    {
      return this->computeBondDistance(bondIdx).norm();
    }

    ////////////////////////////////////////////////////////////////
    // MC Procedures
    /**
     * @brief Randomly add new slip-springs between neighboring nodes
     *
     * @param num Number of slip-springs to attempt to create
     * @param bondType Type identifier for the slip-spring bonds (default: 0,
     * which inherits slipspringBondType)
     * @return Number of slip-springs actually created
     */
    int createSlipSprings(const int num, const int bondType = 0);

    /**
     * @brief Perform Monte Carlo moves to shift slip-springs along polymer
     * chains
     *
     * @param kbT Thermal energy scale for accepting/rejecting moves
     * (default: 1.0)
     * @return Number of successful shift moves performed
     */
    int shiftSlipSprings(const double kbT = 1.);

    /**
     * @brief Perform Monte Carlo moves to relocate slip-springs to new
     * positions
     *
     * @param kbT Thermal energy scale for accepting/rejecting moves
     * (default: 1.0)
     * @return Number of successful relocation moves performed
     */
    int relocateSlipSprings(const double kbT = 1.);

    /**
     * @brief Perform steps of the grand-canonical slip-spring kinetics at fixed
     * bead positions: Glauber hops of all ends, then destruction, then creation
     * at the chain ends.
     *
     * With z the fugacity, the stationary distribution of the slip-springs is
     * z^Z / Z! * exp(-U / k_B T) over all pairs of beads and both orientations.
     *
     * @return Number of hops performed
     */
    long int runSlipSpringKinetics(const long int nSteps = 1,
                                   const double kbT = 1.);

    ////////////////////////////////////////////////////////////////
    // configuration

    /**
     * @brief Configure whether to assume the simulation box is large enough for
     * minimum-image PBC on bonds
     *
     * If false (default), periodic box offsets are tracked per bond so bonds
     * may exceed half the box length without collapsing or flipping direction.
     * If true, minimum-image periodic boundary conditions are applied on every
     * bond evaluation (requires all bonds to remain shorter than half the box
     * length).
     *
     * @param assume Whether to enable the large-box minimum-image assumption
     * (default: true)
     */
    void configAssumeBoxLargeEnough(const bool assume = true)
    {
      if (!assume && this->assumeBoxLargeEnough) {
        this->resetBondOffsets();
      }
      this->forcesDirty =
        this->forcesDirty || (assume != this->assumeBoxLargeEnough);
      this->assumeBoxLargeEnough = assume;
      this->markMetalTopologyDirty();
    }

    /**
     * @brief Check if the simulator assumes the box is large enough for
     * minimum-image PBC on bonds
     *
     * @return true if minimum-image PBC is applied on bonds, false if per-bond
     * periodic box offsets are tracked
     */
    bool assumesBoxLargeEnough() const { return this->assumeBoxLargeEnough; }

    /**
     * @brief Configure the compute backend for DPD force evaluation and
     * integration.
     *
     * @param newBackend Compute backend (CPU, METAL, or AUTO)
     */
    void configBackend(const DPDBackend newBackend);

    /**
     * @brief Get the configured compute backend.
     *
     * @return Configured DPDBackend
     */
    DPDBackend getBackend() const { return this->backend; }

    /**
     * @brief Get the effective compute backend after resolving AUTO.
     *
     * @return Resolved DPDBackend (CPU or METAL)
     */
    DPDBackend getEffectiveBackend() const;

    /**
     * @brief Check whether the Metal GPU DPD backend is available.
     *
     * @return true if Metal acceleration is available
     */
    static bool isMetalAvailable();

    /**
     * @brief Reset accumulated Metal GPU profiling timings.
     */
    void resetMetalProfileTimings();

    /**
     * @brief Get accumulated Metal GPU kernel execution time in milliseconds.
     */
    double getMetalGpuKernelMs() const;

    /**
     * @brief Get accumulated Metal host synchronization time in milliseconds.
     */
    double getMetalHostSyncMs() const;

    /**
     * @brief Configure the simulation time step
     *
     * @param dt Time step size (default: 0.06, must be finite and > 0)
     */
    void configTimeStep(const double newDt = 0.06)
    {
      INVALIDARG_EXP_IFN(std::isfinite(newDt) && newDt > 0.0,
                         "Time step must be finite and positive.");
      // the random force scales with 1 / sqrt(dt)
      this->setForceParameter(this->dt, newDt);
    }

    /**
     * @brief Configure the Verlet skin distance added to the pair cutoff.
     *
     * Calling this switches the simulator from VerletSkinMode::AUTO to
     * VerletSkinMode::FIXED. Set to 0.0 to disable Verlet pair caching and
     * iterate the half-shell directly on every step.
     *
     * @param skin Non-negative finite skin distance
     */
    void configVerletSkin(const double skin)
    {
      INVALIDARG_EXP_IFN(std::isfinite(skin) && skin >= 0.0,
                         "Verlet skin must be finite and non-negative.");
      this->verletSkinMode = VerletSkinMode::FIXED;
      this->verletSkin = skin;
      this->verletValid = false;
    }

    /**
     * @brief Choose whether the Verlet skin is derived from the time step
     * (VerletSkinMode::AUTO, the default) or fixed to the last value passed to
     * configVerletSkin().
     */
    void configVerletSkinMode(const VerletSkinMode mode)
    {
      this->verletSkinMode = mode;
      this->verletValid = false;
    }

    [[nodiscard]] VerletSkinMode getVerletSkinMode() const noexcept
    {
      return this->verletSkinMode;
    }

    /**
     * @brief Get the effective Verlet skin distance for the configured
     * timestep and default cutoff (1.0).
     */
    [[nodiscard]] double getVerletSkin() const noexcept
    {
      return this->resolveEffectiveVerletSkin(this->dt, 1.0);
    }

    /**
     * @brief Get the number of Verlet list rebuilds performed.
     */
    [[nodiscard]] size_t getVerletRebuildCount() const noexcept
    {
      return this->verletRebuildCount;
    }

    /**
     * @brief Configure the lambda parameter for modified velocity Verlet
     * integration
     *
     * @param l Fraction of the time step for which the velocities entering the
     * dissipative forces are extrapolated, in [0, 1] (default: 0.65)
     */
    void configLambda(const double l)
    {
      INVALIDARG_EXP_IFN(std::isfinite(l) && l >= 0.0 && l <= 1.0,
                         "Lambda must be within [0, 1].");
      this->lambda = l;
    }

    double getLambda() const { return this->lambda; }

    /**
     * @brief Configure the spring constant for bond interactions
     *
     * @param nk Spring constant value (default: 2.0, must be finite and >= 0)
     */
    void configSpringConstant(const double nk)
    {
      INVALIDARG_EXP_IFN(std::isfinite(nk) && nk >= 0.0,
                         "Spring constant must be finite and non-negative.");
      this->setForceParameter(this->k, nk);
    }

    /**
     * @brief Configure the rest length of the covalent bond springs
     *
     * Covalent bonds then follow U = k/2 (|r| - r0)^2, as used e.g. by
     * Nikunen et al. (2007) to prevent chain crossing. Slip-springs always
     * keep a zero rest length.
     *
     * @param r0 Rest length (default: 0, must be finite and >= 0)
     */
    void configBondRestLength(const double r0 = 0.)
    {
      INVALIDARG_EXP_IFN(std::isfinite(r0) && r0 >= 0.0,
                         "Bond rest length must be finite and non-negative.");
      this->setForceParameter(this->bondRestLength, r0);
    }

    double getBondRestLength() const { return this->bondRestLength; }

    /**
     * @brief Get the current spring constant value
     *
     * @return Current spring constant
     */
    double getSpringConstant() const { return this->k; }

    /**
     * @brief Configure the lower cutoff distance for slip-spring creation
     *
     * @param lowC Lower cutoff distance (must be non-negative and less than
     * high cutoff)
     */
    void configSlipspringLowCutoff(const double lowC)
    {
      INVALIDARG_EXP_IFN(
        std::isfinite(lowC) && lowC >= 0.0 && lowC < this->highCutoff,
        "The low cutoff must be finite, non-negative, and lower than the high "
        "cutoff.");
      this->lowCutoff = lowC;
    }

    /**
     * @brief Configure the higher cutoff distance for slip-spring creation
     *
     * @param highC Higher cutoff distance (must be greater than low cutoff)
     */
    void configSlipspringHighCutoff(const double highC)
    {
      INVALIDARG_EXP_IFN(
        std::isfinite(highC) && this->lowCutoff < highC,
        "The high cutoff must be finite and greater than the low cutoff.");
      this->highCutoff = highC;
    }

    /**
     * @brief Configure the sigma parameter for DPD interactions
     *
     * This also automatically updates gamma = 0.5 * sigma^2 (target k_B T = 1).
     * Call configGamma afterwards if a non-unit target k_B T is desired.
     * A sigma of 0 switches the thermostat off, see getTargetKbT().
     *
     * @param newSigma Sigma parameter value for noise strength
     */
    void configSigma(const double newSigma)
    {
      INVALIDARG_EXP_IFN(std::isfinite(newSigma) && newSigma >= 0.0,
                         "Sigma must be finite and non-negative.");
      this->setForceParameter(this->sigma, newSigma);
      this->setForceParameter(this->gamma, 0.5 * newSigma * newSigma);
    }

    /**
     * @brief Configure the dissipative friction parameter gamma for DPD
     * interactions independently of sigma.
     *
     * @param newGamma Friction coefficient gamma (must be finite and >= 0)
     */
    void configGamma(const double newGamma)
    {
      INVALIDARG_EXP_IFN(std::isfinite(newGamma) && newGamma >= 0.0,
                         "Gamma must be finite and non-negative.");
      this->setForceParameter(this->gamma, newGamma);
    }

    double getSigma() const { return this->sigma; }

    double getDpdGamma() const { return this->gamma; }

    /**
     * @brief Configure the A parameter for DPD repulsive interactions
     *
     * This is the repulsion between all atom-type pairs that have no
     * override from configPairA().
     *
     * @param newA Repulsion strength parameter
     */
    void configA(const double newA)
    {
      INVALIDARG_EXP_IFN(std::isfinite(newA), "A must be finite.");
      this->setForceParameter(this->A, newA);
      this->rebuildPairATable();
    }

    double getA() const { return this->A; }

    /**
     * @brief Configure the repulsion a_ij between two atom types
     *
     * Enables e.g. the Flory–Huggins mapping of Groot & Warren (1997),
     * a_ij = a_ii + 3.50 chi_ij for single beads and a_ii + 3.27 chi_ij for
     * chains at rho = 3. The value is symmetric in the two
     * types and overrides the global A for this pair.
     *
     * @param typeI First atom type
     * @param typeJ Second atom type
     * @param aij Repulsion strength for this pair of types
     */
    void configPairA(const int typeI, const int typeJ, const double aij)
    {
      INVALIDARG_EXP_IFN(std::isfinite(aij), "a_ij must be finite.");
      this->forcesDirty =
        this->forcesDirty || (this->getPairA(typeI, typeJ) != aij);
      this->pairAOverrides[std::minmax(typeI, typeJ)] = aij;
      this->rebuildPairATable();
    }

    /**
     * @brief Get the repulsion between two atom types
     */
    double getPairA(const int typeI, const int typeJ) const
    {
      const auto it = this->pairAOverrides.find(std::minmax(typeI, typeJ));
      return it == this->pairAOverrides.end() ? this->A : it->second;
    }

    /**
     * @brief Remove all per-type repulsion overrides, so that A applies to
     * all pairs again
     */
    void clearPairA()
    {
      this->forcesDirty = this->forcesDirty || !this->pairAOverrides.empty();
      this->pairAOverrides.clear();
      this->rebuildPairATable();
    }

    void configSlipSpringCollapseHandling(
      const SlipSpringCollapseHandling handling =
        SlipSpringCollapseHandling::RELOCATE_RANDOMLY)
    {
      this->slipSpringCollapseHandling = handling;
    }

    SlipSpringCollapseHandling getSlipSpringCollapseHandling() const
    {
      return this->slipSpringCollapseHandling;
    }

    void configSlipSpringRelocationAcceptance(
      const SlipSpringRelocationAcceptance acceptance =
        SlipSpringRelocationAcceptance::METROPOLIS_HASTINGS)
    {
      this->slipSpringRelocationAcceptance = acceptance;
    }

    SlipSpringRelocationAcceptance getSlipSpringRelocationAcceptance() const
    {
      return this->slipSpringRelocationAcceptance;
    }

    /**
     * @brief Configure whether slip-springs parallel to another bond exert
     * forces
     */
    void configSlipSpringRedundancyHandling(
      const SlipSpringRedundancyHandling handling =
        SlipSpringRedundancyHandling::NO_FORCE);

    SlipSpringRedundancyHandling getSlipSpringRedundancyHandling() const
    {
      return this->slipSpringRedundancyHandling;
    }

    /**
     * @brief Configure whether slip-springs avoid the beads linked by bonds
     * that were formed since the construction of the simulator
     */
    void configSlipSpringCrosslinkHandling(
      const SlipSpringCrosslinkHandling handling =
        SlipSpringCrosslinkHandling::EXCLUDE_BRANCH_POINTS)
    {
      this->slipSpringCrosslinkHandling = handling;
      this->anchorCandidatesValid = false;
      this->rebuildRelocationTargets();
    }

    SlipSpringCrosslinkHandling getSlipSpringCrosslinkHandling() const
    {
      return this->slipSpringCrosslinkHandling;
    }

    /**
     * @brief Configure whether the number of slip-springs is fixed or
     * fluctuates
     *
     * The grand-canonical ensemble creates slip-springs up to the high
     * slip-spring cutoff; the low cutoff is not used.
     */
    void configSlipSpringEnsemble(
      const SlipSpringEnsemble ensemble = SlipSpringEnsemble::CANONICAL)
    {
      this->slipSpringEnsemble = ensemble;
    }

    SlipSpringEnsemble getSlipSpringEnsemble() const
    {
      return this->slipSpringEnsemble;
    }

    /**
     * @brief Configure the fugacity exp(nu / k_B T) of the slip-springs in the
     * grand-canonical ensemble
     */
    void configSlipSpringFugacity(const double fugacity)
    {
      INVALIDARG_EXP_IFN(std::isfinite(fugacity) && fugacity >= 0.0,
                         "The fugacity must be finite and non-negative.");
      this->slipSpringFugacity = fugacity;
    }

    double getSlipSpringFugacity() const { return this->slipSpringFugacity; }

    /**
     * @brief Configure the probability k_B T dt / (zeta_s r_c^2) for a
     * slip-spring end to hop to a given neighbour within one step of the
     * grand-canonical kinetics, if the energy does not change
     */
    void configSlipSpringHopProbability(const double probability = 0.06)
    {
      // up to twice this value, for each of two neighbours
      INVALIDARG_EXP_IFN(std::isfinite(probability) && probability > 0.0 &&
                           probability <= 0.25,
                         "The hop probability must be within (0, 0.25].");
      this->slipSpringHopProbability = probability;
    }

    double getSlipSpringHopProbability() const
    {
      return this->slipSpringHopProbability;
    }

    /**
     * @brief Configure the time integration scheme
     */
    void configIntegrator(
      const DPDIntegrator newIntegrator = DPDIntegrator::GROOT_WARREN)
    {
      requireBackendSupport(
        this->backend, newIntegrator, this->randomForceDistribution);
      this->integrator = newIntegrator;
    }

    DPDIntegrator getIntegrator() const { return this->integrator; }

    /**
     * @brief Configure the distribution of the random pair forces
     */
    void configRandomForceDistribution(
      const RandomForceDistribution distribution =
        RandomForceDistribution::UNIFORM)
    {
      requireBackendSupport(this->backend, this->integrator, distribution);
      this->randomForceDistribution = distribution;
    }

    RandomForceDistribution getRandomForceDistribution() const
    {
      return this->randomForceDistribution;
    }

    /**
     * @brief Configure whether runSimulation() prints a table with the time
     * spent in each part of the simulation to std::cout (default: off)
     */
    void configPrintTimings(const bool enable = true)
    {
      this->printTimings = enable;
    }

    bool getPrintTimings() const { return this->printTimings; }

    void configPairVirialContribution(
      const PairVirialContribution contribution =
        PairVirialContribution::ALL_PAIR_FORCES)
    {
      this->pairVirialContribution = contribution;
    }

    PairVirialContribution getPairVirialContribution() const
    {
      return this->pairVirialContribution;
    }

    void configAllowRelocationInNetwork(const bool allowReloc)
    {
      this->allowRelocationInNetwork = allowReloc;
      this->rebuildRelocationTargets();
    }

    void startMeasuringMSDForAtoms(const std::vector<size_t>& atomIds);

    void configNumStepsMC(const long int steps = 500)
    {
      INVALIDARG_EXP_IFN(steps >= 0,
                         "Number of MC steps must be non-negative.");
      this->nStepsMC = steps;
    }

    int getSlipSpringBondType() const { return this->slipspringBondType; }

    long int getNumStepsMC() const { return this->nStepsMC; }

    void configNumStepsDPD(const long int steps = 500)
    {
      INVALIDARG_EXP_IFN(steps > 0, "Number of DPD steps must be positive.");
      this->nStepsDPD = steps;
    }

    long int getNumStepsDPD() const { return this->nStepsDPD; }

    void configShiftPossibilityEmpty(
      const bool shiftPossibilityEmptyConfig = true)
    {
      this->shiftPossibilityEmpty = shiftPossibilityEmptyConfig;
    }
    bool getShiftPossibilityEmpty() const
    {
      return this->shiftPossibilityEmpty;
    }

    void configShiftOneAtATime(const bool shiftOne = false)
    {
      this->shiftOneAtATime = shiftOne;
    }

    bool getShiftOneAtATime() const { return this->shiftOneAtATime; }

    void configBoxDeformation(const pylimer_tools::entities::Box& newBox)
    {
      this->deformationTargetBox = newBox;
      this->doDeformation = true;
    }

    /**
     * @brief Affinely deform the box and all coordinates at once, and
     * re-evaluate the forces and the stress tensor
     */
    void deformBoxImmediately(const pylimer_tools::entities::Box& newBox);

    /**
     * @brief Configure the formation of covalent bonds during the simulation
     *
     * @param numBondsToForm Number of bonds to form; 0 stops bond formation, in
     * which case the functionality limits are not checked
     * @param numBondsPerType Maximum number of bonds per atom, by atom type
     */
    void configBondFormation(
      const int numBondsToForm,
      const std::unordered_map<int, int>& numBondsPerType,
      const double bondFormationDist = 1.1,
      const int formBondEvery = 10,
      const int formFrom = 2,
      const int formTo = 1,
      const bool allowIntramolecular = true)
    {
      INVALIDARG_EXP_IFN(numBondsToForm >= 0,
                         "Number of bonds to form must be >= 0, got " +
                           std::to_string(numBondsToForm) + ".");
      INVALIDARG_EXP_IFN(
        std::isfinite(bondFormationDist) && bondFormationDist > 0.0,
        "Bond formation distance must be finite and > 0, got " +
          std::to_string(bondFormationDist) + ".");
      INVALIDARG_EXP_IFN(formBondEvery > 0,
                         "Bond formation iteration must be > 0, got " +
                           std::to_string(formBondEvery) + ".");
      std::unordered_map<int, int> currentMaxFuncPerType;
      const size_t numAtomsToCheck =
        numBondsToForm > 0 ? static_cast<size_t>(this->numAtoms) : 0;
      for (size_t i = 0; i < numAtomsToCheck; ++i) {
        const int t = this->atomTypes[i];
        const int f = this->idxFunctionalities[static_cast<Eigen::Index>(i)];
        const std::unordered_map<int, int>::iterator it =
          currentMaxFuncPerType.find(t);
        if (it == currentMaxFuncPerType.end()) {
          currentMaxFuncPerType.emplace(t, f);
        } else if (f > it->second) {
          it->second = f;
        }
      }
      for (const std::pair<const int, int>& typeEntry : currentMaxFuncPerType) {
        const std::unordered_map<int, int>::const_iterator reqIt =
          numBondsPerType.find(typeEntry.first);
        const int requestedMax =
          reqIt != numBondsPerType.end() ? reqIt->second : 0;
        if (reqIt != numBondsPerType.end() || typeEntry.first == formFrom ||
            typeEntry.first == formTo) {
          INVALIDARG_EXP_IFN(
            requestedMax >= typeEntry.second,
            "Number of bonds per type must be bigger than their current "
            "functionality. Got issue with type " +
              std::to_string(typeEntry.first) +
              ": it currently has a functionality of " +
              std::to_string(typeEntry.second) + ", but " +
              std::to_string(requestedMax) + " was requested.");
        }
      }
      this->bondsToForm = numBondsToForm;
      this->maxBondsPerType = numBondsPerType;
      this->bondFormationDistance = bondFormationDist;
      this->formBondsEvery = formBondEvery;
      this->atomTypeBondFormationFrom = formFrom;
      this->atomTypeBondFormationTo = formTo;
      this->allowIntramolecularBondFormation = allowIntramolecular;
    }

    int getNrOfBondsToForm() const { return this->bondsToForm; }

    /**
     * @brief Try to form as many bonds as we can
     *
     */
    void attemptBondFormation();

    /**
     * @brief Determine which slip-springs exert forces.
     *
     * See SlipSpringRedundancyHandling. A slip-spring with both ends on the
     * same bead has no net force, and is only active with FULL_FORCE.
     */
    void resetSlipSpringActivity();

    void resetSlipSpringActivity(const size_t atomIdx);

    ////////////////////////////////////////////////////////////////
    // results access & export

    pylimer_tools::entities::Universe getUniverse(
      bool withSlipsprings = true) const;

    double getTimestep() const override { return this->dt; }
    double getCurrentTime(double /* currentStep */) const override
    {
      return this->currentTime;
    }

    long int getCurrentTimestep() const { return this->currentStep; }

    /**
     * @brief Get access to the current stress tensor
     *
     * Follows the pressure tensor sign convention \f$\mathbf{P} =
     * -\boldsymbol{\sigma}\f$ (positive in compression), so that the scalar
     * pressure is \f$P = \frac{1}{3}\operatorname{tr}(\mathbf{P})\f$.
     *
     * @return Current 3x3 stress (pressure) tensor matrix
     */
    Eigen::Matrix3d getStressTensor() const override
    {
      return this->currentStressTensor;
    }

    /**
     * @brief Get the number of successful slip-spring shift moves performed
     *
     * @return Number of shifts performed
     */
    long int getNumShifts() const override { return this->numShifts; }

    /**
     * @brief Get the number of successful slip-spring relocation moves
     * performed
     *
     * @return Number of relocations performed
     */
    long int getNumRelocations() const override { return this->numRelocations; }

    /**
     * @brief Get the total number of particles in the system
     *
     * @return Number of particles (same as getNumAtoms)
     */
    size_t getNumParticles() const override
    {
      return static_cast<size_t>(this->numAtoms);
    }

    /**
     * @brief Get the current number of slip-springs
     *
     * @return Number of slip-springs in the system
     */
    size_t getNumSlipSprings() const
    {
      return static_cast<size_t>(this->numSlipSprings);
    }

    /**
     * @brief Get the number of regular bonds (excluding slip-springs)
     *
     * @return Number of regular bonds
     */
    size_t getNumBonds() const override
    {
      return static_cast<size_t>(this->numBonds);
    }

    /**
     * @brief Get the number of extra bonds (slip-springs)
     *
     * @return Number of slip-springs
     */
    size_t getNumExtraBonds() const override
    {
      return static_cast<size_t>(this->numSlipSprings);
    }

    /**
     * @brief Get the number of bonds to be formed during simulation
     *
     * @return Number of bonds to form
     */
    long int getNumBondsToForm() const override { return this->bondsToForm; }

    /**
     * @brief Get the total number of atoms in the system
     *
     * @return Number of atoms
     */
    size_t getNumAtoms() const override
    {
      return static_cast<size_t>(this->numAtoms);
    }

    /**
     * @brief Get the number of extra atoms (always 0 for DPD simulations)
     *
     * @return 0 (no extra atoms in DPD)
     */
    size_t getNumExtraAtoms() const override { return 0; }

    /**
     * @brief Get the current simulation box volume
     *
     * @return Simulation box volume
     */
    double getVolume() const override { return this->box.getVolume(); }

    /**
     * @brief Get gamma parameter (not used in DPD, returns -1)
     *
     * @return -1 (not applicable for DPD)
     */
    double getGamma() const override { return -1.; }

    /**
     * @brief Get residual (not used in DPD, returns -1)
     *
     * @return -1 (not applicable for DPD)
     */
    double getResidual() const override { return -1.; }

    /**
     * @brief Get the lengths of all bonds in the system
     *
     * @return Vector containing the length of each bond
     */
    Eigen::VectorXd getBondLengths() const override;

    /**
     * @brief Get the current particle coordinates
     *
     * @return Vector of particle coordinates (x1,y1,z1,x2,y2,z2,...)
     */
    Eigen::VectorXd getCoordinates() const override;

    /**
     * @brief Get the current particle velocities
     *
     * @return Vector of particle velocities (vx1,vy1,vz1,vx2,vy2,vz2,...)
     */
    Eigen::VectorXd getVelocities() const;

    /**
     * @brief Get the thermal energy k_B T at which the slip-spring Monte Carlo
     * moves of runSimulation() are sampled.
     *
     * This is the target sigma^2 / (2 * gamma) of the DPD thermostat. Without
     * friction and noise (sigma = gamma = 0), there is no thermostat and the
     * beads follow Newtonian dynamics; their only temperature is the
     * instantaneous kinetic one, which is returned then. With noise but no
     * friction, the system heats up without bound, and the result is infinite.
     */
    double getTargetKbT() const
    {
      if (this->hasThermostat()) {
        return (this->sigma * this->sigma) / (2.0 * this->gamma);
      }
      return this->sigma > 0.0 ? std::numeric_limits<double>::infinity()
                               : this->getTemperature();
    }

    /** Whether friction couples the beads to a finite target temperature. */
    [[nodiscard]] bool hasThermostat() const noexcept
    {
      return this->gamma > 0.0;
    }

    /**
     * @brief Get the current system temperature
     *
     * @return Current temperature computed from kinetic energy
     */
    double getTemperature() const override;

    ////////////////////////////////////////////////////////////////
    // validation

    /**
     * @brief Validate the current simulation state for debugging purposes
     *
     * Performs comprehensive checks on internal data structure consistency
     * and throws exceptions if issues are found.
     */
    void validateState() const;

    /**
     * @brief Static validation method for debugging (currently empty)
     */
    static void validateDebugState();

    /**
     * @brief Validate the neighbor list consistency for debugging purposes
     *
     * @param cutoff Cutoff distance to check against neighbor list
     */
    void validateNeighbourlist(double cutoff) const;

    /**
     * @brief Generate a random number from uniform distribution with mean 0,
     * std 1
     *
     * @return Random number from uniform distribution
     */
    double getUniformRandMean0Std1()
    {
      return this->uniform_rand_mean0std1(this->e2);
    }

    /**
     * @brief Generate a random number from uniform distribution between 0 and 1
     *
     * @return Random number between 0 and 1
     */
    double getUniformRandBetween0And1()
    {
      return this->uniform_rand_between_0_1(this->e2);
    }

    /**
     * @brief Initialize thread-private PRNGs for thread-safe OpenMP execution
     *
     * The current step enters the seeds, as re-creating the generators during a
     * simulation must not replay the noise of its start.
     */
    void initThreadRNGs()
    {
#ifdef OPENMP_FOUND
      int nThreads =
        this->numOmpThreads > 0 ? this->numOmpThreads : omp_get_max_threads();
      this->threadRNGs.resize(static_cast<size_t>(nThreads));
      for (int t = 0; t < nThreads; ++t) {
        std::string threadSeed =
          this->currentSeedString + "_omp_thread_" + std::to_string(t) +
          (this->currentStep > 0 ? "_step_" + std::to_string(this->currentStep)
                                 : "");
        std::seed_seq seedSeq(threadSeed.begin(), threadSeed.end());
        this->threadRNGs[static_cast<size_t>(t)] = std::mt19937(seedSeq);
      }
#endif
    }

    /**
     * @brief Get the number of OpenMP threads being used
     *
     * @return Number of OpenMP threads (1 if OpenMP not available)
     */
    int getNumOmpThreads() const
    {
#ifdef OPENMP_FOUND
      return this->numOmpThreads > 0 ? this->numOmpThreads
                                     : omp_get_max_threads();
#endif
      return 1; // no OpenMP found, so only one thread
    }

    /**
     * @brief Set the number of OpenMP threads to use
     *
     * @param numThreads Number of threads (must be 1 if OpenMP not available)
     */
    void setNumOmpThreads(const int numThreads)
    {
#ifdef OPENMP_FOUND
      INVALIDARG_EXP_IFN(numThreads > 0, "Number of threads must be positive.");
      this->numOmpThreads = numThreads;
      this->initThreadRNGs();
#else
      INVALIDARG_EXP_IFN(
        numThreads == 1,
        "Cannot set number of OpenMP threads, OpenMP not found.");
#endif
    }

    ////////////////////////////////////////////////////////////////
    // serialization

#ifdef CEREALIZABLE
    template<class Archive>
    void serialize(Archive& ar, std::uint32_t const version)
    {
      RUNTIME_EXP_IFN(version >= 13,
                      "This DPDSimulator was serialized by an earlier version "
                      "of pylimer-tools, and cannot be loaded anymore.");
      ar(cereal::virtual_base_class<OutputSupportingSimulation>(this));
      // configuration
      ar(is2D,
         assumeBoxLargeEnough,
         allowRelocationInNetwork,
         shiftPossibilityEmpty,
         shiftOneAtATime,
         slipSpringCollapseHandling,
         slipSpringRelocationAcceptance,
         slipSpringRedundancyHandling,
         slipSpringCrosslinkHandling,
         slipSpringEnsemble,
         slipSpringFugacity,
         slipSpringHopProbability,
         integrator,
         randomForceDistribution,
         crossLinkerType,
         slipspringBondType,
         lowCutoff,
         highCutoff,
         A,
         pairAOverrides,
         sigma,
         gamma,
         k,
         bondRestLength,
         pairVirialContribution,
         dt,
         lambda,
         nStepsDPD,
         nStepsMC,
         doDeformation,
         verletSkin,
         verletSkinMode,
         backend,
         printTimings);
      // state of bond formation
      ar(bondsToForm,
         maxBondsPerType,
         bondFormationDistance,
         formBondsEvery,
         atomTypeBondFormationFrom,
         atomTypeBondFormationTo,
         allowIntramolecularBondFormation,
         initialMoleculeIdx);
      // simulation state
      ar(currentStep,
         currentTime,
         numShifts,
         numRelocations,
         currentVelocitiesPlus,
         currentVelocities,
         currentForces,
         forcesDirty,
         currentStressTensor);
      // randomness
      ar(e2,
         uniform_rand_mean0std1,
         uniform_rand_between_0_1,
         currentSeedString,
         threadRNGs,
         numOmpThreads,
         metalStepCounter);
      // structure; chainEndIndices is stored for its order, so that a restarted
      // run draws the same relocation candidates as an uninterrupted one
      ar(numAtoms,
         numBonds,
         numInitialBonds,
         numSlipSprings,
         box,
         deformationTargetBox,
         coordinates,
         idxFunctionalities,
         atomTypes,
         atomIds,
         chainEndIndices,
         bondPartnersA,
         bondPartnersB,
         bondTypes,
         bondBoxOffsets,
         slipSpringActive,
         neighbourlist);
      if constexpr (Archive::is_loading::value) {
        this->rebuildBondAdjacency();
        this->rebuildChainEndPositions();
        this->anchorCandidatesValid = false;
        this->verletValid = false;
        // files written during a run may contain an outdated neighbour list
        if (this->numAtoms > 0) {
          this->neighbourlistDirty = true;
          this->ensureNeighbourListCurrent();
        }
        this->uniqueAtomTypes.clear();
        this->rebuildPairATable();
        this->resetMetalBackendOnLoad();
        if (this->threadRNGs.size() <
            static_cast<size_t>(this->getNumOmpThreads())) {
          this->initThreadRNGs();
        }
      }
    }

    static DPDSimulator readRestartFile(const std::string& filename)
    {
      DPDSimulator res;
      pylimer_tools::utils::deserializeFromFile<DPDSimulator>(res, filename);
      return res;
    };

    static DPDSimulator readRestartString(const std::string& data)
    {
      DPDSimulator res;
      pylimer_tools::utils::deserializeFromString<DPDSimulator>(res, data);
      return res;
    };

    void writeRestartFile(const std::string& filename) override
    {
      pylimer_tools::utils::serializeToFile<DPDSimulator>(*this, filename);
    };
#endif

  protected:
    void deformBoxImmediatelyImpl(const pylimer_tools::entities::Box& newBox,
                                  const bool refreshState);

    void addEdges(const std::vector<long int>& fromIndices,
                  const std::vector<long int>& toIndices,
                  const std::vector<int>& edgeTypesToAdd);

    void updateRelocationTargetStatus(const size_t atomIdx);

    bool areCovalentlyBonded(const size_t atomA, const size_t atomB) const;

    int getMaxBondsForType(const int atomType) const;
    void addSlipSprings(const std::vector<size_t>& partnerA,
                        const std::vector<size_t>& partnerB,
                        const int bondType = 9);

    /**
     * @param proposalRatio The probability to propose the reverse move divided
     * by the one to propose this move (Hastings' correction)
     */
    bool acceptMetropolisMove(const double deltaEnergy,
                              const double kbT,
                              const double proposalRatio = 1.0);

    /**
     * @brief Relative probability for a relocation to propose the given pair,
     * see SlipSpringRelocationAcceptance
     *
     * The number of neighbours of @p atomA may be passed if it is known.
     */
    double relocationProposalWeight(const size_t atomA,
                                    const size_t atomB,
                                    Eigen::ArrayXi& neighbours,
                                    std::vector<size_t>& candidates,
                                    const int numCandidatesOfA = 0);

    /** Probability to propose the reverse of a shift between two neighbouring
     * beads, divided by the one of the shift itself. */
    double railProposalRatio(const size_t from, const size_t to) const;

    int relocateSlipSpringsImpl(const double kbT);
    int shiftSlipSpringsImpl(const double kbT);

    int collectSlipSpringPartnerCandidates(const size_t centerAtom,
                                           Eigen::ArrayXi& neighbours,
                                           std::vector<size_t>& candidates);
    std::optional<RailStep> proposeRailStep(const size_t partner);

    void setSlipSpringPartners(
      const size_t springIdx,
      const size_t newPartnerA,
      const size_t newPartnerB,
      const Eigen::Vector3d* const explicitOffset = nullptr);

    bool attemptSlipSpringShift(const size_t springIdx,
                                const size_t endToShift,
                                const double kbT = 1.);

    bool attemptSlipSpringShift(const size_t springIdx, const double kbT = 1.);

    void replaceSlipSpringPartner(const size_t springIdx,
                                  const size_t partnerBefore,
                                  const size_t partnerAfter);

    /**
     * @brief Reset the offset required for the PBC bonds,
     *
     * This enables us having bonds longer than the box.
     * However, when calling this function, you reset that fact, i.e., only
     * call this if you are sure that you currently do not have bonds that
     * escape the box.
     *
     */
    void resetBondOffsets();

    [[nodiscard]] Eigen::Vector3d computeMinimumImageOffset(
      Eigen::Index bondIdx) const;
    void resetBondOffset(int bondIdx);
  };
};
}

#ifdef CEREALIZABLE
CEREAL_REGISTER_TYPE(pylimer_tools::sim::dpd::DPDSimulator);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
  pylimer_tools::sim::OutputSupportingSimulation,
  pylimer_tools::sim::dpd::DPDSimulator);
CEREAL_CLASS_VERSION(pylimer_tools::sim::dpd::DPDSimulator, 13);
#endif

#endif
