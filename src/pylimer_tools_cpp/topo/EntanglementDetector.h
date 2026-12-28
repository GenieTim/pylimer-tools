#ifndef ENTANGLEMENT_DETECTOR_H
#define ENTANGLEMENT_DETECTOR_H

#include "../entities/Box.h"
#include "../entities/Universe.h"
#include "../sim/MCSimulator.h"
#include "../sim/MEHPUtilityStructures.h"
#include "../utils/StringUtils.h"
#include "../utils/utilityMacros.h"
#include <Eigen/Dense>
#include <algorithm>
#include <string>
#include <vector>

namespace pylimer_tools::topo::entanglement_detection {

/**
 * @brief Filtering mode for entanglement sampling.
 */
enum class EntanglementFilteringMode
{
  NONE = 0,          ///< No filtering: all entanglements retained
  OMIT_INACTIVE = 1, ///< Melt density mode: sample from all strands, omit from
                     ///< output if touching dangling/sol
  PRUNE_UPFRONT = 2  ///< Active-only mode: topologically peel leaves upfront,
                     ///< sample strictly between active strands
};

/**
 * @brief Convert string to EntanglementFilteringMode
 */
inline EntanglementFilteringMode
parseEntanglementFilteringMode(const std::string& str)
{
  const std::string s = pylimer_tools::utils::toLowerCase(str);
  if (s == "prune_upfront" || s == "prune" || s == "active_only") {
    return EntanglementFilteringMode::PRUNE_UPFRONT;
  }
  if (s == "none" || s == "unfiltered") {
    return EntanglementFilteringMode::NONE;
  }
  if (s == "omit_inactive" || s == "omit" || s == "filtered") {
    return EntanglementFilteringMode::OMIT_INACTIVE;
  }
  INVALIDARG_EXP_IFN(
    false,
    "Unknown entanglement filtering mode: '" + str +
      "'. Expected 'none', 'omit_inactive', or 'prune_upfront'.");
  return EntanglementFilteringMode::OMIT_INACTIVE;
}

inline std::string
to_string(const EntanglementFilteringMode mode)
{
  switch (mode) {
    case EntanglementFilteringMode::NONE:
      return "none";
    case EntanglementFilteringMode::PRUNE_UPFRONT:
      return "prune_upfront";
    case EntanglementFilteringMode::OMIT_INACTIVE:
    default:
      return "omit_inactive";
  }
}

struct TopologicalLeafPeelingResult
{
  std::vector<bool> strandIsIgnored;
  std::vector<bool> crosslinkerIsIgnored;
};

/**
 * @brief Perform iterative 2-core topological leaf peeling on a
 * CrosslinkerUniverse.
 *
 * Iteratively removes crosslinkers with at most one non-loop incident strand
 * and no primary loops (`activeNonLoopDegree <= 1 && primaryLoopCount == 0`),
 * as well as any free or dangling strands (`strandFrom < 0 || strandTo < 0`).
 *
 * @note This is a purely graph-theoretic operation on `strandFrom`/`strandTo`
 * and does not inspect coordinates, box dimensions, or periodic boundary
 * conditions (PBC). Consequently:
 * - Crosslinker-less solvent rings (`strandFrom < 0 || strandTo < 0`) are
 *   always pruned, even if they wrap across the PBC.
 * - Primary loops (`strandFrom == strandTo >= 0`) and multi-crosslinker
 *   cycles are always retained in the 2-core, even if they close locally
 *   without crossing the PBC. Note that in an entangled network (e.g. with
 *   entanglements or slip-links), even a non-PBC primary loop can become
 *   elastically active if an entanglement is associated with it; in a pure
 *   phantom network without entanglements, however, a non-PBC loop relaxes to
 *   zero tension.
 * To distinguish PBC-spanning (or entangled) active loops from local
 * zero-tension loops, use force-balance relaxation (e.g., `MEHPNetwork` /
 * `MEHPSimulator` with `assumeBoxLargeEnough = false`).
 *
 * @param crosslinkerUniverse The crosslinker & strand representation
 * @return TopologicalLeafPeelingResult containing boolean flags for both
 * strands and crosslinkers
 */
TopologicalLeafPeelingResult
peelTopologicalLeavesDetailed(
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse);

/**
 * @brief Perform iterative 2-core topological leaf peeling on a
 * CrosslinkerUniverse.
 *
 * @note Purely topological (ignores coordinates and PBC); see
 * `peelTopologicalLeavesDetailed` for details on how local vs. PBC-spanning
 * loops are treated.
 *
 * @param crosslinkerUniverse The crosslinker & strand representation
 * @return std::vector<bool> Boolean vector indicating which strands are peeled
 * (ignored)
 */
std::vector<bool>
peelTopologicalLeaves(
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse);

struct AtomPairEntanglements
{
  /**
   * pairs of atom ids
   */
  std::vector<std::pair<size_t, size_t>> pairsOfAtoms = {};
  /**
   * For each atom, the index of the pair it is associated with, or -1 if
   * none
   */
  std::vector<long int> pairOfAtom = {};

  /**
   * @brief Constructor for AtomPairEntanglements
   *
   * @param pairs Vector of atom pairs (default: empty)
   * @param pairIndices Vector of pair indices for each atom (default: empty)
   */
  AtomPairEntanglements(
    const std::vector<std::pair<size_t, size_t>>& pairs = {},
    const std::vector<long int>& pairIndices = {})
    : pairsOfAtoms(pairs)
    , pairOfAtom(pairIndices)
  {
  }
};

struct StrandPairEntanglements
{
  /**
   * First strand index for each entanglement
   */
  std::vector<size_t> strandIdx1 = {};
  /**
   * Second strand index for each entanglement
   */
  std::vector<size_t> strandIdx2 = {};
  /**
   * Fractional contour position in (0, 1) along strand 1 for each entanglement
   */
  std::vector<double> alpha1 = {};
  /**
   * Fractional contour position in (0, 1) along strand 2 for each entanglement
   */
  std::vector<double> alpha2 = {};
  /**
   * 0-based bead index in strand 1 for each entanglement
   */
  std::vector<size_t> beadIdx1 = {};
  /**
   * 0-based bead index in strand 2 for each entanglement
   */
  std::vector<size_t> beadIdx2 = {};
  /**
   * Sampled x coordinate of each entanglement (midpoint of the two sampled
   * beads in a consistent periodic frame)
   */
  Eigen::VectorXd x;
  /**
   * Sampled y coordinate of each entanglement
   */
  Eigen::VectorXd y;
  /**
   * Sampled z coordinate of each entanglement
   */
  Eigen::VectorXd z;
  /**
   * Sampled 3D coordinates of the bead on strand 1 (stored as 3*N flat vector)
   */
  Eigen::VectorXd position1;
  /**
   * Sampled 3D coordinates of the bead on strand 2 (stored as 3*N flat vector,
   * in the minimum-image frame of position1)
   */
  Eigen::VectorXd position2;
  /**
   * Vector from the start of strand 1 to its sampled bead, following the
   * contour, i.e., not reduced to the minimum image (stored as 3*N flat
   * vector). The start is the cross-link `strandFrom`, or `strandTo` if only
   * that end is attached. For free strands, it is an arbitrary point, common to
   * all entanglements on the strand. Optional: if empty, the periodic image of
   * an entanglement is the one closest to the straight line between the ends.
   */
  Eigen::VectorXd contourVector1;
  /**
   * As `contourVector1`, for the bead on strand 2
   */
  Eigen::VectorXd contourVector2;

  size_t size() const { return this->strandIdx1.size(); }

  /**
   * @brief Convert strand-level entanglements into AtomPairEntanglements
   * using the deterministic atom/vertex ordering of MCUniverseGenerator.
   *
   * @param crosslinkerUniverse the crosslinker universe
   * @return AtomPairEntanglements
   */
  AtomPairEntanglements toAtomPairEntanglements(
    const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse)
    const;
};

/**
 * @brief Deterministically realize the internal bead coordinates of a single
 * strand in a CrosslinkerUniverse using a per-strand PRNG seed.
 *
 * @param box the simulation box
 * @param cu the crosslinker & strand representation
 * @param strandIdx index of the strand in cu
 * @param strandSeed deterministic per-strand PRNG seed
 * @param nMcSteps number of Monte Carlo equilibration steps (default: 0); not
 * used by EXACT_GAUSSIAN
 * @param equilibrationMode how to sample the bead positions
 * @return Eigen::VectorXd 3 * cu.beadsInStrand[strandIdx] coordinates
 */
Eigen::VectorXd
sampleStrandBeadsOnDemand(
  const pylimer_tools::entities::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
  size_t strandIdx,
  uint64_t strandSeed,
  int nMcSteps = 0,
  pylimer_tools::sim::ChainEquilibrationMode equilibrationMode =
    pylimer_tools::sim::ChainEquilibrationMode::METROPOLIS_MC);

/**
 * @brief Sample spatial entanglements on a CrosslinkerUniverse using
 * per-strand bounding boxes and on-demand Brownian bridge bead resampling.
 * Only strand seeds and bounding boxes are stored, achieving O(N_strands)
 * memory scaling while sampling from the exact
 * discrete multi-bead chain conformations.
 *
 * @param box the simulation box
 * @param crosslinkerUniverse the crosslinker & strand representation
 * @param nrOfEntanglementsToSample the maximum number of entanglements to
 * sample
 * @param upperCutoff the upper distance cutoff within which two beads can
 * entangle
 * @param lowerCutoff the lower distance cutoff
 * @param minimumNrOfEntanglements the minimum number of entanglements to sample
 * @param sameStrandCutoff the minimum number of bonds between two entangled
 * beads on the same strand
 * @param seed the random seed
 * @param filteringMode filtering mode (NONE, OMIT_INACTIVE, or PRUNE_UPFRONT)
 * @param nMcSteps number of Monte Carlo equilibration steps for chain
 * resampling (default: 0); not used by EXACT_GAUSSIAN
 * @param equilibrationMode how to sample the bead positions
 * @return StrandPairEntanglements
 */
StrandPairEntanglements
randomlyFindEntanglementsOnDemand(
  const pylimer_tools::entities::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse,
  const size_t nrOfEntanglementsToSample,
  const double upperCutoff,
  const double lowerCutoff = 0.,
  const size_t minimumNrOfEntanglements = 0,
  const double sameStrandCutoff = 3,
  const std::string& seed = "",
  EntanglementFilteringMode filteringMode =
    EntanglementFilteringMode::OMIT_INACTIVE,
  int nMcSteps = 0,
  pylimer_tools::sim::ChainEquilibrationMode equilibrationMode =
    pylimer_tools::sim::ChainEquilibrationMode::METROPOLIS_MC);

inline StrandPairEntanglements
randomlyFindEntanglementsOnDemand(
  const pylimer_tools::entities::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse,
  const size_t nrOfEntanglementsToSample,
  const double upperCutoff,
  const double lowerCutoff,
  const size_t minimumNrOfEntanglements,
  const double sameStrandCutoff,
  const std::string& seed,
  const bool filterDanglingAndSoluble,
  const int nMcSteps = 0)
{
  return randomlyFindEntanglementsOnDemand(
    box,
    crosslinkerUniverse,
    nrOfEntanglementsToSample,
    upperCutoff,
    lowerCutoff,
    minimumNrOfEntanglements,
    sameStrandCutoff,
    seed,
    filterDanglingAndSoluble ? EntanglementFilteringMode::OMIT_INACTIVE
                             : EntanglementFilteringMode::NONE,
    nMcSteps);
}

inline StrandPairEntanglements
randomlyFindEntanglements(
  const pylimer_tools::entities::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse,
  const size_t nrOfEntanglementsToSample,
  const double upperCutoff,
  const double lowerCutoff = 0.,
  const size_t minimumNrOfEntanglements = 0,
  const double sameStrandCutoff = 3,
  const std::string& seed = "",
  const EntanglementFilteringMode filteringMode =
    EntanglementFilteringMode::OMIT_INACTIVE,
  const int nMcSteps = 0)
{
  return randomlyFindEntanglementsOnDemand(box,
                                           crosslinkerUniverse,
                                           nrOfEntanglementsToSample,
                                           upperCutoff,
                                           lowerCutoff,
                                           minimumNrOfEntanglements,
                                           sameStrandCutoff,
                                           seed,
                                           filteringMode,
                                           nMcSteps);
}

inline StrandPairEntanglements
randomlyFindEntanglements(
  const pylimer_tools::entities::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse,
  const size_t nrOfEntanglementsToSample,
  const double upperCutoff,
  const double lowerCutoff,
  const size_t minimumNrOfEntanglements,
  const double sameStrandCutoff,
  const std::string& seed,
  const bool filterDanglingAndSoluble,
  const int nMcSteps = 0)
{
  return randomlyFindEntanglementsOnDemand(box,
                                           crosslinkerUniverse,
                                           nrOfEntanglementsToSample,
                                           upperCutoff,
                                           lowerCutoff,
                                           minimumNrOfEntanglements,
                                           sameStrandCutoff,
                                           seed,
                                           filterDanglingAndSoluble,
                                           nMcSteps);
}

/**
 * @brief Randomly find pairs of atoms that are close together and could be
 * entanglements
 *
 * @param universe the universe with all the atoms etc.
 * @param nrOfEntanglementsToSample the nr of entanglements to find
 * @param upperCutoff the cut-off distance within which two atoms are
 * considered close enough
 * @param lowerCutoff
 * @param minimumNrOfEntanglements the minimum number of entanglements to
 * find
 * @param sameStrandCutoff the number of beads required between two atoms of
 * the same strand
 * @param seed the random seed
 * @param crossLinkerType the type of the crosslink atoms
 * @param ignoreCrosslinks
 * @param filteringMode filtering mode (NONE, OMIT_INACTIVE, or PRUNE_UPFRONT)
 * @return AtomPairEntanglements
 */
AtomPairEntanglements
randomlyFindEntanglements(const pylimer_tools::entities::Universe& universe,
                          const size_t nrOfEntanglementsToSample,
                          const double upperCutoff,
                          const double lowerCutoff = 0.,
                          const size_t minimumNrOfEntanglements = 0,
                          const double sameStrandCutoff = 3,
                          const std::string& seed = "",
                          int crossLinkerType = 2,
                          bool ignoreCrosslinks = true,
                          EntanglementFilteringMode filteringMode =
                            EntanglementFilteringMode::OMIT_INACTIVE);

inline AtomPairEntanglements
randomlyFindEntanglements(const pylimer_tools::entities::Universe& universe,
                          const size_t nrOfEntanglementsToSample,
                          const double upperCutoff,
                          const double lowerCutoff,
                          const size_t minimumNrOfEntanglements,
                          const double sameStrandCutoff,
                          const std::string& seed,
                          const int crossLinkerType,
                          const bool ignoreCrosslinks,
                          const bool filterDanglingAndSoluble)
{
  return randomlyFindEntanglements(universe,
                                   nrOfEntanglementsToSample,
                                   upperCutoff,
                                   lowerCutoff,
                                   minimumNrOfEntanglements,
                                   sameStrandCutoff,
                                   seed,
                                   crossLinkerType,
                                   ignoreCrosslinks,
                                   filterDanglingAndSoluble
                                     ? EntanglementFilteringMode::OMIT_INACTIVE
                                     : EntanglementFilteringMode::NONE);
}

/**
 * @brief Legacy alias for randomlyFindEntanglements using modern Eigen cell
 * lists and topological leaf peeling.
 */
inline AtomPairEntanglements
randomlyFindEntanglementsV2(const pylimer_tools::entities::Universe& universe,
                            const size_t nrOfEntanglementsToSample,
                            const double upperCutoff,
                            const double lowerCutoff = 0.,
                            const size_t minimumNrOfEntanglements = 0,
                            const double sameStrandCutoff = 3,
                            const std::string& seed = "",
                            int crossLinkerType = 2,
                            bool ignoreCrosslinks = true,
                            EntanglementFilteringMode filteringMode =
                              EntanglementFilteringMode::OMIT_INACTIVE)
{
  return randomlyFindEntanglements(universe,
                                   nrOfEntanglementsToSample,
                                   upperCutoff,
                                   lowerCutoff,
                                   minimumNrOfEntanglements,
                                   sameStrandCutoff,
                                   seed,
                                   crossLinkerType,
                                   ignoreCrosslinks,
                                   filteringMode);
}

inline AtomPairEntanglements
randomlyFindEntanglementsV2(const pylimer_tools::entities::Universe& universe,
                            const size_t nrOfEntanglementsToSample,
                            const double upperCutoff,
                            const double lowerCutoff,
                            const size_t minimumNrOfEntanglements,
                            const double sameStrandCutoff,
                            const std::string& seed,
                            const int crossLinkerType,
                            const bool ignoreCrosslinks,
                            const bool filterDanglingAndSoluble)
{
  return randomlyFindEntanglements(universe,
                                   nrOfEntanglementsToSample,
                                   upperCutoff,
                                   lowerCutoff,
                                   minimumNrOfEntanglements,
                                   sameStrandCutoff,
                                   seed,
                                   crossLinkerType,
                                   ignoreCrosslinks,
                                   filterDanglingAndSoluble
                                     ? EntanglementFilteringMode::OMIT_INACTIVE
                                     : EntanglementFilteringMode::NONE);
}

/**
 * @brief Cycle basis selection mode for network-wide loop entanglement
 * detection.
 */
enum class LoopCycleMode
{
  MINIMUM_CYCLE_BASIS = 0, ///< Deduplicate multi-strand cycles using GF(2)
                           ///< minimum cycle basis
  MINIMAL_PER_STRAND = 1   ///< Retain minimal contractible cycle(s) per strand
                           ///< without GF(2) basis pruning
};

inline LoopCycleMode
parseLoopCycleMode(const std::string& str)
{
  const std::string s = pylimer_tools::utils::toLowerCase(str);
  if (s == "minimum_cycle_basis" || s == "mcb" || s == "basis") {
    return LoopCycleMode::MINIMUM_CYCLE_BASIS;
  }
  if (s == "minimal_per_strand" || s == "per_strand" || s == "minimal") {
    return LoopCycleMode::MINIMAL_PER_STRAND;
  }
  INVALIDARG_EXP_IFN(
    false,
    "Unknown loop cycle mode: '" + str +
      "'. Expected 'minimum_cycle_basis' or 'minimal_per_strand'.");
  return LoopCycleMode::MINIMUM_CYCLE_BASIS;
}

inline std::string
to_string(const LoopCycleMode mode)
{
  switch (mode) {
    case LoopCycleMode::MINIMAL_PER_STRAND:
      return "minimal_per_strand";
    case LoopCycleMode::MINIMUM_CYCLE_BASIS:
    default:
      return "minimum_cycle_basis";
  }
}

/**
 * @brief Result of network-wide topological loop-catenation entanglement
 * detection.
 */
struct LoopEntanglementResult
{
  AtomPairEntanglements atomPairEntanglements;
  std::vector<size_t> strandIdx1 = {};
  std::vector<size_t> strandIdx2 = {};
  std::vector<int> linkingNumbers = {};
  std::vector<double> minPairDistances = {};
  size_t nrOfCycles = 0;
  size_t nrOfUnsignedIntersections = 0;
  size_t nrOfLinkedCyclePairs = 0;

  [[nodiscard]] size_t size() const
  {
    return this->atomPairEntanglements.pairsOfAtoms.size();
  }
};

/**
 * @brief Detect non-unraveling topological entanglements across a Universe by
 * extracting contractible polymer cycles, computing signed Gauss linking
 * numbers under periodic boundary conditions, and deduplicating multi-cycle
 * strand-pair hooks.
 *
 * @param universe The polymer network Universe
 * @param crossLinkerType Atom type ID for chemical crosslinkers (default: 2)
 * @param maxCycleOrder Maximum number of strands per cycle (default: 8)
 * @param upperCutoff Optional maximum 3D bead-pair distance (< 0 disables,
 * default: -1.0)
 * @param sameStrandCutoff Minimum bond separation between entangled beads on
 * the same strand / across a shared junction (default: 3.0)
 * @param cycleMode Cycle basis extraction mode (default: MINIMUM_CYCLE_BASIS)
 * @param filteringMode Filtering mode for inactive/soluble rings (default:
 * OMIT_INACTIVE)
 * @return LoopEntanglementResult
 */
LoopEntanglementResult
detectLoopEntanglements(
  const pylimer_tools::entities::Universe& universe,
  int crossLinkerType = 2,
  int maxCycleOrder = 8,
  double upperCutoff = -1.0,
  double sameStrandCutoff = 3.0,
  LoopCycleMode cycleMode = LoopCycleMode::MINIMUM_CYCLE_BASIS,
  EntanglementFilteringMode filteringMode =
    EntanglementFilteringMode::OMIT_INACTIVE);

}

#endif
