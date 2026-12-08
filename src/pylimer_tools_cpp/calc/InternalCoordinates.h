#pragma once

#include "../entities/EntityTypes.h"

#include <Eigen/Core>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

namespace pylimer_tools::entities {
class Universe;
}

namespace pylimer_tools::calc {

/**
 * @brief Compute minimum-image PBC displacement vectors (pos[to] - pos[from])
 * for each specified bond pair.
 *
 * @param u The universe containing atom coordinates and box geometry.
 * @param bondFrom Atom IDs of bond start atoms.
 * @param bondTo Atom IDs of bond end atoms.
 * @return Matrix of shape (bondFrom.size(), 3) with one displacement row per
 * bond.
 */
[[nodiscard]] Eigen::MatrixX3d
computeBondDisplacements(const entities::Universe& u,
                         std::span<const entities::AtomId> bondFrom,
                         std::span<const entities::AtomId> bondTo);

/**
 * @brief Compute minimum-image x-components of bond displacements.
 */
[[nodiscard]] std::vector<double>
computeDxs(const entities::Universe& u,
           std::span<const entities::AtomId> bondFrom,
           std::span<const entities::AtomId> bondTo);

/**
 * @brief Compute minimum-image y-components of bond displacements.
 */
[[nodiscard]] std::vector<double>
computeDys(const entities::Universe& u,
           std::span<const entities::AtomId> bondFrom,
           std::span<const entities::AtomId> bondTo);

/**
 * @brief Compute minimum-image z-components of bond displacements.
 */
[[nodiscard]] std::vector<double>
computeDzs(const entities::Universe& u,
           std::span<const entities::AtomId> bondFrom,
           std::span<const entities::AtomId> bondTo);

/**
 * @brief Compute raw (non-PBC-wrapped) bond vectors pos[to] - pos[from] for all
 * bonds in the universe graph.
 */
[[nodiscard]] std::vector<Eigen::Vector3d>
computeBondVectors(const entities::Universe& u);

/**
 * @brief Detect all unique 3-atom bond angles in the universe bond graph.
 */
[[nodiscard]] entities::AngleList
detectAngles(const entities::Universe& u);

/**
 * @brief Detect all unique 4-atom dihedral angles in the universe bond graph.
 */
[[nodiscard]] entities::DihedralList
detectDihedralAngles(const entities::Universe& u);

/**
 * @brief Compute the angle values (in radians) for all angles stored in the
 * universe, applying minimum-image PBC to each bond vector from the central
 * atom.
 */
[[nodiscard]] std::vector<double>
computeAngles(const entities::Universe& u);

/**
 * @brief Infer unwrapped coordinates along each molecule (omitting
 * crosslinkerType) and update the universe's atoms in place.
 */
void
inferCoordinates(entities::Universe& u, int crosslinkerType);

/**
 * @brief Topologically subdivide chains between crosslinkers according to
 * interpolationFactor, returning pairs of 0-based vertex indices.
 */
[[nodiscard]] std::vector<std::pair<size_t, size_t>>
interpolateEdges(const entities::Universe& u,
                 int crosslinkerType,
                 double interpolationFactor);

} // namespace pylimer_tools::calc
