#pragma once

#include "../entities/EntityTypes.h"

#include <vector>

namespace pylimer_tools::entities {
class Universe;
}

namespace pylimer_tools::topo {

/**
 * @brief Perform iterative 2-core topological leaf peeling on a Universe.
 *
 * Converts @p u into a CrosslinkerUniverse via @ref toCrosslinkerUniverse and
 * forwards to @ref entanglement_detection::peelTopologicalLeaves.
 *
 * @param u The polymer network Universe.
 * @param crosslinkerType Atom type ID for chemical crosslinkers (default: 2).
 * @return Boolean vector of length equal to the number of strands, where true
 *         indicates a peeled (ignored) strand.
 */
[[nodiscard]] std::vector<bool>
peelTopologicalLeaves(const entities::Universe& u, int crosslinkerType = 2);

/**
 * @brief Identify elastically active atoms via 2-core topological leaf peeling.
 *
 * Purely topological (ignores coordinates and periodic boundary conditions).
 * Crosslinkers and degree > 2 hubs not peeled by 2-core leaf peeling are marked
 * active, as are all vertices belonging to network strands or attached primary
 * loops whose endpoint crosslinker(s) are active. Crosslinker-less rings have
 * no active crosslinker endpoint and remain inactive.
 *
 * @param u The polymer network Universe.
 * @param crosslinkerType Atom type ID for chemical crosslinkers (default: 2).
 * @return Boolean vector of length u.getNrOfAtoms() where true indicates an
 *         active atom.
 */
[[nodiscard]] std::vector<bool>
identifyActiveAtoms(const entities::Universe& u, int crosslinkerType = 2);

/**
 * @brief Identify vertices associated with obviously dangling and free chains.
 *
 * Iteratively walks inward from degree-0 and degree-1 vertices along the CSR
 * bond graph, marking degree-0 vertices as FREE_CHAIN and dangling chains or
 * branches as DANGLING_CHAIN while leaving 2-core vertices as UNDEFINED.
 * When @p distinguishFree is true, connected components without a 2-core (all
 * vertices dangling) are upgraded to FREE_CHAIN.
 *
 * @param u The polymer network Universe.
 * @param distinguishFree Whether to reclassify isolated dangling components
 *                        without a 2-core as MoleculeType::FREE_CHAIN.
 * @return Vector of MoleculeType values of length u.getNrOfAtoms().
 */
[[nodiscard]] std::vector<entities::MoleculeType>
identifyObviouslyDanglingAtoms(const entities::Universe& u,
                               bool distinguishFree = false);

} // namespace pylimer_tools::topo
