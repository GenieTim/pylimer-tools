#pragma once

#include "../entities/EntityTypes.h"
#include "../entities/Universe.h"
#include "../utils/CrosslinkerUniverseStats.h"

#include <Eigen/Core>
#include <cstddef>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace pylimer_tools::calc {

/**
 * @brief Compute summary statistics over all bond lengths in a Universe.
 *
 * @param u The Universe to inspect
 * @return utils::BondLengthStats Aggregated bond length statistics
 */
[[nodiscard]] utils::BondLengthStats
computeBondLengthStats(const entities::Universe& u);

/**
 * @brief Compute the PBC-wrapped length of every bond in a Universe.
 *
 * @param u The Universe to inspect
 * @return std::vector<double> Bond lengths in edge-index order
 */
[[nodiscard]] std::vector<double>
computeBondLengths(const entities::Universe& u);

/**
 * @brief Compute the arithmetic mean of all bond lengths in a Universe.
 *
 * @param u The Universe to inspect
 * @return double Mean bond length (0.0 if there are no bonds)
 */
[[nodiscard]] double
computeMeanBondLength(const entities::Universe& u);

/**
 * @brief Compute the mean squared bond length across all bonds in a Universe.
 *
 * @param u The Universe to inspect
 * @return double Mean squared bond length (0.0 if there are no bonds)
 */
[[nodiscard]] double
computeMeanSquaredBondLength(const entities::Universe& u);

// The end-to-end functions below (except the one by molecule key) share these
// rules: every strand of the selected category contributes, including those of
// zero length (e.g. primary loops that do not wind around the periodic box,
// or single-bead chains). With implyImageFlags, the image flags of the atoms
// are ignored and derived along each strand contour, which requires all bonds
// to be shorter than half the box.

/**
 * @brief Compute end-to-end vectors for strands matching @p category.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type treated as crosslinker
 * @param category Strand topology filter
 * @param implyImageFlags Whether to derive image flags along strand contours
 * @return Eigen::MatrixX3d Matrix with one end-to-end vector per matching row
 */
[[nodiscard]] Eigen::MatrixX3d
computeEndToEndVectors(
  const entities::Universe& u,
  int crossLinkerType = 2,
  utils::StrandCategory category = utils::StrandCategory::ALL,
  bool implyImageFlags = true);

/**
 * @brief Compute the minimum-image vector between the two crosslinkers of
 *        every network strand or free chain with exactly two crosslinkers.
 *        Primary loops and dangling chains are skipped.
 *        The vectors point from the crosslinker with the lower atom ID to the
 *        one with the higher atom ID.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type treated as crosslinker
 * @return std::vector<std::pair<std::string, Eigen::Vector3d>> Pairs of the
 *         molecule key (see Molecule::getKey) and its vector
 */
[[nodiscard]] std::vector<std::pair<std::string, Eigen::Vector3d>>
computeEndToEndVectorsByMoleculeKey(const entities::Universe& u,
                                    int crossLinkerType = 2);

/**
 * @brief Compute summary statistics over strand end-to-end distances.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type treated as crosslinker
 * @param category Strand topology filter
 * @param implyImageFlags Whether to derive image flags along strand contours
 * @return utils::EndToEndStats Aggregated end-to-end distance statistics
 */
[[nodiscard]] utils::EndToEndStats
computeEndToEndStats(
  const entities::Universe& u,
  int crossLinkerType = 2,
  utils::StrandCategory category = utils::StrandCategory::NETWORK_STRAND,
  bool implyImageFlags = true);

/**
 * @brief Compute end-to-end distances for all strands in a Universe.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type treated as crosslinker
 * @param implyImageFlags Whether to derive image flags along strand contours
 * @return std::vector<double> End-to-end distances for each strand
 */
[[nodiscard]] std::vector<double>
computeEndToEndDistances(const entities::Universe& u,
                         int crossLinkerType = 2,
                         bool implyImageFlags = true);

/**
 * @brief Compute the mean end-to-end distance across all strands.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type treated as crosslinker
 * @param implyImageFlags Whether to derive image flags along strand contours
 * @return double Mean end-to-end distance (0.0 if no qualifying strands)
 */
[[nodiscard]] double
computeMeanEndToEndDistance(const entities::Universe& u,
                            int crossLinkerType = 2,
                            bool implyImageFlags = true);

/**
 * @brief Compute the mean square end-to-end distance across all strands.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type treated as crosslinker
 * @param onlyThoseWithTwoCrosslinkers If true, restrict to NETWORK_STRAND
 * @param implyImageFlags Whether to derive image flags along strand contours
 * @return double Mean square end-to-end distance (0.0 if no qualifying strands)
 */
[[nodiscard]] double
computeMeanSquareEndToEndDistance(const entities::Universe& u,
                                  int crossLinkerType = 2,
                                  bool onlyThoseWithTwoCrosslinkers = false,
                                  bool implyImageFlags = true);

/**
 * @brief Compute the mean number of atoms per molecule after omitting
 * @p crossLinkerType.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type to omit during molecule decomposition
 * @return double Mean strand length (0.0 if there are no molecules)
 */
[[nodiscard]] double
getMeanStrandLength(const entities::Universe& u, int crossLinkerType);

/**
 * @brief Compute the weight-average molecular weight (Mw) after omitting
 * @p crossLinkerType.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type to omit during molecule decomposition
 * @return double Weight-average molecular weight (0.0 if total mass is 0.0)
 */
[[nodiscard]] double
computeWeightAverageMolecularWeight(const entities::Universe& u,
                                    int crossLinkerType);

/**
 * @brief Compute the number-average molecular weight (Mn) after omitting
 * @p crossLinkerType.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type to omit during molecule decomposition
 * @return double Number-average molecular weight (0.0 if no molecules)
 */
[[nodiscard]] double
computeNumberAverageMolecularWeight(const entities::Universe& u,
                                    int crossLinkerType);

/**
 * @brief Compute the polydispersity index (Mw / Mn) after omitting
 * @p crossLinkerType.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type to omit during molecule decomposition
 * @return double Polydispersity index (0.0 if Mn == 0.0 and Mw == 0.0)
 */
[[nodiscard]] double
computePolydispersityIndex(const entities::Universe& u, int crossLinkerType);

/**
 * @brief Compute weight fractions per atom type (or number fractions when no
 * masses are stored).
 *
 * @param u The Universe to inspect
 * @return std::map<int, double> Map from atom type to fraction
 */
[[nodiscard]] std::map<int, double>
computeWeightFractions(const entities::Universe& u);

/**
 * @brief Compute the weight fraction and number fraction of primary dangling
 * chains in a Universe.
 *
 * Uses per-type masses from @c u.getMasses(), defaulting to @c 1.0 for any
 * atom type without an explicitly configured mass.
 *
 * @param u The Universe to inspect
 * @param crossLinkerType Atom type treated as crosslinker
 * @return std::pair<double, double> { weightDangling / weightTotal,
 *         numDangling / numTotal } ({ 0.0, 0.0 } if empty; weight fraction is
 *         0.0 if total mass is 0.0)
 */
[[nodiscard]] std::pair<double, double>
computeDanglingChainWeightFraction(const entities::Universe& u,
                                   int crossLinkerType = 2);

/**
 * @brief Compute a lower bound on the soluble weight fraction by summing the
 * masses of cycle-free connected components below the mass threshold.
 *
 * A connected multigraph component is cycle-free (no self-loops, parallel
 * edges, primary loops, or higher cycles) if and only if
 * @c nEdges == nVertices - 1.
 *
 * @param u The Universe to inspect
 * @param relTol Fraction of the largest component mass used as threshold when
 *        @p absTol is not provided
 * @param absTol Optional absolute mass threshold overriding @p relTol
 * @return double Lower-bound soluble weight fraction (0.0 if empty or total
 *         mass is 0.0)
 */
[[nodiscard]] double
computeLowerBoundSolubleWeightFraction(
  const entities::Universe& u,
  double relTol = 0.75,
  std::optional<double> absTol = std::nullopt);

/**
 * @brief Compute the weight fraction of connected clusters associated with
 * any of the specified @p atomIds.
 *
 * @param u The Universe to inspect
 * @param atomIds Atom IDs identifying clusters to include
 * @return double Weight fraction of matching clusters (0.0 if empty/zero mass)
 */
[[nodiscard]] double
computeWeightFractionOfClustersAssociatedWith(
  const entities::Universe& u,
  std::span<const entities::AtomId> atomIds);

/**
 * @brief Compute the total mass of every connected cluster, in the order of
 * the connected components.
 *
 * @param u The Universe to inspect
 * @return std::vector<double> One mass per cluster
 */
[[nodiscard]] std::vector<double>
computeClusterMasses(const entities::Universe& u);

/**
 * @brief Determine the maximum bond functionality (degree without self-loops)
 * per atom type.
 *
 * @param u The Universe to inspect
 * @return std::map<int, int> Map from atom type to maximum degree
 */
[[nodiscard]] std::map<int, int>
determineFunctionalityPerType(const entities::Universe& u);

/**
 * @brief Determine the mean bond functionality (degree without self-loops)
 * per present atom type.
 *
 * @param u The Universe to inspect
 * @return std::map<int, double> Map from atom type to mean degree
 */
[[nodiscard]] std::map<int, double>
determineEffectiveFunctionalityPerType(const entities::Universe& u);

/**
 * @brief Compute the instantaneous kinetic temperature from atom velocities.
 *
 * @param u The Universe to inspect
 * @param dimensions Spatial dimensionality (2 or 3)
 * @param kb Boltzmann constant
 * @return double Kinetic temperature (0.0 if universe has no atoms)
 */
[[nodiscard]] double
computeTemperature(const entities::Universe& u,
                   int dimensions = 3,
                   double kb = 1.0);

/**
 * @brief Compute the total mass of all atoms in a Universe.
 *
 * @param u The Universe to inspect
 * @return double Total mass
 */
[[nodiscard]] double
computeTotalMass(const entities::Universe& u);

/**
 * @brief Compute the total mass of all atoms using explicit per-type masses.
 *
 * @param u The Universe to inspect
 * @param massPerTypeToUse Mapping from atom type to mass
 * @return double Total mass
 */
[[nodiscard]] double
computeTotalMassWithMasses(const entities::Universe& u,
                           const std::map<int, double>& massPerTypeToUse);

/**
 * @brief Count the number of atoms of each atom type.
 *
 * @param u The Universe to inspect
 * @return std::map<int, int> Map from atom type to atom count
 */
[[nodiscard]] std::map<int, int>
countAtomTypes(const entities::Universe& u);

/**
 * @brief Count ordered atom pairs falling into closed distance shells
 * [distances[i], distances[i + 1]].
 *
 * @param u The Universe to inspect
 * @param distances Strictly increasing non-negative shell boundaries
 * @param unwrapped Whether to use unwrapped coordinates instead of PBC
 * @return std::vector<size_t> Counts per shell of length distances.size() - 1
 */
[[nodiscard]] std::vector<size_t>
countAtomsInSkinDistance(const entities::Universe& u,
                         const std::vector<double>& distances,
                         bool unwrapped = false);

} // namespace pylimer_tools::calc
