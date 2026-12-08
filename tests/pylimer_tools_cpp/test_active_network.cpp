#include "../../src/pylimer_tools_cpp/entities/EntityTypes.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/topo/ActiveNetwork.h"
#include "../../src/pylimer_tools_cpp/topo/Decomposition.h"

#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <vector>

namespace pe = pylimer_tools::entities;
namespace pt = pylimer_tools::topo;

namespace {

void
addAtomsAtOrigin(pe::Universe& u,
                 const std::vector<pe::AtomId>& ids,
                 const std::vector<int>& types)
{
  const size_t n = ids.size();
  const std::vector<double> zerosD(n, 0.0);
  const std::vector<int> zerosI(n, 0);
  u.addAtoms(ids, types, zerosD, zerosD, zerosD, zerosI, zerosI, zerosI);
}

} // namespace

TEST_CASE("peelTopologicalLeaves and identifyActiveAtoms classify 2-core, "
          "primary loops, dangling/free chains, solvent rings, and 0-bead "
          "self-loops",
          "[topo][ActiveNetwork]")
{
  SECTION("Empty universe")
  {
    const pe::Universe emptyU(10.0, 10.0, 10.0);
    CHECK(pt::peelTopologicalLeaves(emptyU, 2).empty());
    CHECK(pt::identifyActiveAtoms(emptyU, 2).empty());
  }

  SECTION("Comprehensive polymer network topology")
  {
    pe::Universe u(20.0, 20.0, 20.0);
    // Crosslinkers (type 2):
    //   1..4: active 2-core crosslinkers
    //   5: leaf crosslinker (degree 1 via bead 15 to active crosslinker 4,
    //      plus dangling arm)
    //   6: isolated crosslinker with 0-bead self-loop
    //
    // Beads (type 1):
    //   7, 8:   active network strand 1 - 7 - 8 - 2
    //   9:      active network strand 2 - 9 - 3
    //   10:     active network strand 3 - 10 - 4
    //   11:     active network strand 4 - 11 - 1
    //   12:     active chord strand 1 - 12 - 3
    //   13, 14: active primary loop on active crosslinker 1: 1 - 13 - 14 - 1
    //   15:     inactive bridge 4 - 15 - 5 (leaf crosslinker 5)
    //   16, 17: inactive dangling chain on leaf crosslinker 5: 5 - 16 - 17
    //   18, 19: inactive dangling chain on active crosslinker 2: 2 - 18 - 19
    //   20, 21, 22: inactive free chain: 20 - 21 - 22
    //   23, 24, 25, 26: crosslinker-less solvent ring: 23 - 24 - 25 - 26 - 23
    //   27:     isolated non-crosslinker bead with 0-bead self-loop: 27 - 27
    //   Plus 0-bead self-loop on active crosslinker 2: 2 - 2
    std::vector<pe::AtomId> ids;
    std::vector<int> types;
    for (int id = 1; id <= 27; ++id) {
      ids.push_back(id);
      types.push_back((id <= 6) ? 2 : 1);
    }
    addAtomsAtOrigin(u, ids, types);

    u.addBonds(
      {
        1,  7,  8,      // 1 - 7 - 8 - 2
        2,  9,          // 2 - 9 - 3
        3,  10,         // 3 - 10 - 4
        4,  11,         // 4 - 11 - 1
        1,  12,         // 1 - 12 - 3
        1,  13, 14,     // 1 - 13 - 14 - 1 (2-bead primary loop)
        2,              // 2 - 2 (0-bead self-loop on active crosslinker)
        6,              // 6 - 6 (0-bead self-loop on isolated crosslinker)
        4,  15,         // 4 - 15 - 5 (to leaf crosslinker 5)
        5,  16,         // 5 - 16 - 17 (dangling on leaf crosslinker)
        2,  18,         // 2 - 18 - 19 (dangling on active crosslinker)
        20, 21,         // 20 - 21 - 22 (free chain)
        23, 24, 25, 26, // 23 - 24 - 25 - 26 - 23 (solvent ring)
        27              // 27 - 27 (0-bead self-loop on non-crosslinker)
      },
      { 7, 8,  2, 9,  3,  10, 4,  11, 1,  12, 3,  13, 14, 1, 2,
        6, 15, 5, 16, 17, 18, 19, 21, 22, 24, 25, 26, 23, 27 });

    const std::vector<bool> active = pt::identifyActiveAtoms(u, 2);
    REQUIRE(active.size() == 27);

    // Helper by 1-based atom ID
    const auto isAtomActive = [&](const pe::AtomId id) -> bool {
      return active[static_cast<size_t>(u.getIdxByAtomId(id))];
    };

    // Active 2-core crosslinkers
    CHECK(isAtomActive(1));
    CHECK(isAtomActive(2));
    CHECK(isAtomActive(3));
    CHECK(isAtomActive(4));

    // Active 2-core network strand beads
    CHECK(isAtomActive(7));
    CHECK(isAtomActive(8));
    CHECK(isAtomActive(9));
    CHECK(isAtomActive(10));
    CHECK(isAtomActive(11));
    CHECK(isAtomActive(12));

    // Active primary loop attached to active crosslinker 1
    CHECK(isAtomActive(13));
    CHECK(isAtomActive(14));

    // Isolated crosslinker with 0-bead self-loop is kept by 2-core peeling
    // (primaryLoopCount == 1 prevents peeling)
    CHECK(isAtomActive(6));

    // Inactive leaf crosslinker & its bridge/dangling strands
    CHECK_FALSE(isAtomActive(5));
    CHECK_FALSE(isAtomActive(15));
    CHECK_FALSE(isAtomActive(16));
    CHECK_FALSE(isAtomActive(17));

    // Inactive dangling chain on active crosslinker 2
    CHECK_FALSE(isAtomActive(18));
    CHECK_FALSE(isAtomActive(19));

    // Inactive free chain
    CHECK_FALSE(isAtomActive(20));
    CHECK_FALSE(isAtomActive(21));
    CHECK_FALSE(isAtomActive(22));

    // Inactive crosslinker-less solvent ring
    CHECK_FALSE(isAtomActive(23));
    CHECK_FALSE(isAtomActive(24));
    CHECK_FALSE(isAtomActive(25));
    CHECK_FALSE(isAtomActive(26));

    // Inactive 0-bead self-loop on non-crosslinker atom
    CHECK_FALSE(isAtomActive(27));

    // Verify peelTopologicalLeaves strand-level flags align with
    // decomposeStrands
    const pt::StrandDecomposition decomp = pt::decomposeStrands(u, 2);
    const std::vector<bool> peeled = pt::peelTopologicalLeaves(u, 2);
    REQUIRE(peeled.size() == decomp.nrOfStrands());

    size_t keptCount = 0;
    size_t peeledCount = 0;
    for (size_t s = 0; s < decomp.nrOfStrands(); ++s) {
      const std::span<const pe::VertexIdx> verts = decomp.verticesOf(s);
      const pe::MoleculeType st = decomp.strandTypes[s];
      if (st == pe::MoleculeType::NETWORK_STRAND) {
        // Strand 4-15-5 contains leaf crosslinker 5 -> peeled; all 5 core
        // strands -> kept
        bool hasLeafXl = false;
        for (const pe::VertexIdx v : verts) {
          if (u.getAtomIdByIdx(v) == 5) {
            hasLeafXl = true;
          }
        }
        CHECK(peeled[s] == hasLeafXl);
      } else if (st == pe::MoleculeType::PRIMARY_LOOP) {
        // Solvent ring (starts at 23) and non-crosslinker self-loop (27) have
        // no crosslinker -> peeled; primary loops at crosslinkers 1, 2, 6 ->
        // kept
        const pe::AtomId firstId = u.getAtomIdByIdx(verts.front());
        const bool isCrosslinkerLoop =
          (firstId == 1 || firstId == 2 || firstId == 6);
        CHECK(peeled[s] == !isCrosslinkerLoop);
      } else {
        // DANGLING_CHAIN and FREE_CHAIN -> peeled
        CHECK(peeled[s]);
      }

      if (peeled[s]) {
        ++peeledCount;
      } else {
        ++keptCount;
      }
    }
    // Kept: 5 core network strands + 3 crosslinker primary loops (1-13-14-1,
    // 2-2, 6-6) = 8
    CHECK(keptCount == 8);
    // Peeled: 4-15-5, 5-16-17, 2-18-19, 20-21-22, 23-24-25-26, 27-27 = 6
    CHECK(peeledCount == 6);
  }
}

TEST_CASE("identifyObviouslyDanglingAtoms prevents cluster bleed and handles "
          "isolated and free chains",
          "[topo][ActiveNetwork]")
{
  SECTION("Empty universe")
  {
    const pe::Universe emptyU(10.0, 10.0, 10.0);
    CHECK(pt::identifyObviouslyDanglingAtoms(emptyU, true).empty());
    CHECK(pt::identifyObviouslyDanglingAtoms(emptyU, false).empty());
  }

  SECTION("Regression test: verticesOfCluster.clear() prevents cluster-bleed "
          "from 2-core dangling arms when a later cluster is a free chain")
  {
    pe::Universe u(20.0, 20.0, 20.0);
    // Cluster 0 (lower vertex indices 0..5, IDs 1..6):
    //   2-core ring: 1 - 2 - 3 - 4 - 1
    //   dangling arm attached to vertex 0 (ID 1): 1 - 5 - 6
    // Cluster 1 (higher vertex indices 6..8, IDs 7..9):
    //   free chain: 7 - 8 - 9
    addAtomsAtOrigin(u, { 1, 2, 3, 4, 5, 6, 7, 8, 9 }, std::vector<int>(9, 1));
    u.addBonds({ 1, 2, 3, 4, 1, 5, 7, 8 }, { 2, 3, 4, 1, 5, 6, 8, 9 });

    const std::vector<pe::MoleculeType> typesDistinguish =
      pt::identifyObviouslyDanglingAtoms(u, true);
    REQUIRE(typesDistinguish.size() == 9);

    // Cluster 0 ring stays UNDEFINED
    for (size_t v = 0; v < 4; ++v) {
      CHECK(typesDistinguish[v] == pe::MoleculeType::UNDEFINED);
    }
    // Cluster 0 dangling arm MUST stay DANGLING_CHAIN (must NOT become
    // FREE_CHAIN)
    CHECK(typesDistinguish[4] == pe::MoleculeType::DANGLING_CHAIN);
    CHECK(typesDistinguish[5] == pe::MoleculeType::DANGLING_CHAIN);
    // Cluster 1 free chain is upgraded to FREE_CHAIN
    CHECK(typesDistinguish[6] == pe::MoleculeType::FREE_CHAIN);
    CHECK(typesDistinguish[7] == pe::MoleculeType::FREE_CHAIN);
    CHECK(typesDistinguish[8] == pe::MoleculeType::FREE_CHAIN);

    // With distinguishFree = false, both dangling arm and free chain stay
    // DANGLING_CHAIN
    const std::vector<pe::MoleculeType> typesNoDistinguish =
      pt::identifyObviouslyDanglingAtoms(u, false);
    REQUIRE(typesNoDistinguish.size() == 9);
    for (size_t v = 0; v < 4; ++v) {
      CHECK(typesNoDistinguish[v] == pe::MoleculeType::UNDEFINED);
    }
    for (size_t v = 4; v < 9; ++v) {
      CHECK(typesNoDistinguish[v] == pe::MoleculeType::DANGLING_CHAIN);
    }
  }

  SECTION("Isolated single atom and multi-atom free chains with "
          "distinguishFree true/false")
  {
    pe::Universe u(20.0, 20.0, 20.0);
    // Vertex 0 (ID 1): isolated degree-0 atom
    // Vertices 1..2 (IDs 2..3): free dimer 2 - 3
    // Vertices 3..6 (IDs 4..7): free 3-arm star centered at 4 (4-5, 4-6, 4-7)
    addAtomsAtOrigin(u, { 1, 2, 3, 4, 5, 6, 7 }, std::vector<int>(7, 1));
    u.addBonds({ 2, 4, 4, 4 }, { 3, 5, 6, 7 });

    const std::vector<pe::MoleculeType> typesTrue =
      pt::identifyObviouslyDanglingAtoms(u, true);
    REQUIRE(typesTrue.size() == 7);
    for (size_t v = 0; v < 7; ++v) {
      CHECK(typesTrue[v] == pe::MoleculeType::FREE_CHAIN);
    }

    const std::vector<pe::MoleculeType> typesFalse =
      pt::identifyObviouslyDanglingAtoms(u, false);
    REQUIRE(typesFalse.size() == 7);
    // Degree-0 isolated bead is always classified as FREE_CHAIN
    CHECK(typesFalse[0] == pe::MoleculeType::FREE_CHAIN);
    // Connected free chains/stars without a 2-core are DANGLING_CHAIN when
    // distinguishFree = false
    for (size_t v = 1; v < 7; ++v) {
      CHECK(typesFalse[v] == pe::MoleculeType::DANGLING_CHAIN);
    }
  }
}
