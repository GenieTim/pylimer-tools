#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/EntityTypes.h"
#include "../../src/pylimer_tools_cpp/entities/Molecule.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseState.h"
#include "../../src/pylimer_tools_cpp/topo/Decomposition.h"
#include <Eigen/Core>
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pe = pylimer_tools::entities;
namespace pt = pylimer_tools::topo;

namespace {

pe::Universe
makeUniverse(const pe::Box& box,
             const std::vector<pe::AtomId>& ids,
             const std::vector<int>& types,
             const std::vector<double>& x,
             const std::vector<double>& y,
             const std::vector<double>& z,
             const std::vector<pe::AtomId>& bondFrom = {},
             const std::vector<pe::AtomId>& bondTo = {},
             const std::vector<int>& bondTypes = {})
{
  pe::Universe u(box);
  if (!ids.empty()) {
    const std::vector<int> zeros(ids.size(), 0);
    u.addAtoms(ids, types, x, y, z, zeros, zeros, zeros);
  }
  if (!bondFrom.empty()) {
    if (bondTypes.empty()) {
      u.addBonds(bondFrom, bondTo);
    } else {
      u.addBonds(bondFrom, bondTo, bondTypes);
    }
  }
  return u;
}

} // namespace

TEST_CASE("decomposeStrands and getChainsWithCrosslinker handle edge cases",
          "[topo][Decomposition]")
{
  SECTION("Empty universe produces zero strands and zero molecules")
  {
    const pe::Universe empty(10.0, 10.0, 10.0);
    const pt::StrandDecomposition decomp = pt::decomposeStrands(empty, 2);
    CHECK(decomp.nrOfStrands() == 0);
    CHECK(decomp.strandVertices.empty());
    CHECK(decomp.strandEdges.empty());
    CHECK(decomp.strandVertexOffsets.size() == 1);
    CHECK(decomp.strandEdgeOffsets.size() == 1);
    CHECK(pt::getChainsWithCrosslinker(empty, 2).empty());
    CHECK(pt::getMolecules(empty).empty());
    CHECK(pt::getMolecules(empty, 2).empty());
    CHECK(pt::getNrOfMolecules(empty) == 0);
    CHECK(pt::getClusters(empty).empty());
    CHECK(pt::getNrOfClusters(empty) == 0);
    CHECK(pt::getClusterSizes(empty).empty());

    const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
      pt::toCrosslinkerUniverse(empty, 2);
    CHECK(cu.xlinkTypes.empty());
    CHECK(cu.strandFrom.empty());

    const pe::Universe net = pt::getNetworkOfCrosslinker(empty, 2);
    CHECK(net.getNrOfAtoms() == 0);
    CHECK(net.getNrOfBonds() == 0);
  }

  SECTION("Isolated bead vs isolated crosslinker")
  {
    const pe::Universe u = makeUniverse(pe::Box(10.0, 10.0, 10.0),
                                        { 1, 2 },
                                        { 1, 2 },
                                        { 1.0, 5.0 },
                                        { 0.0, 0.0 },
                                        { 0.0, 0.0 });

    const pt::StrandDecomposition decomp = pt::decomposeStrands(u, 2);
    REQUIRE(decomp.nrOfStrands() == 1);
    CHECK(decomp.strandTypes[0] == pe::MoleculeType::FREE_CHAIN);
    CHECK(decomp.strandClosesLoop[0] == 0);
    CHECK(decomp.verticesOf(0).size() == 1);
    CHECK(decomp.verticesOf(0)[0] == u.getIdxByAtomId(1));
    CHECK(decomp.edgesOf(0).empty());

    const std::vector<pe::Molecule> chains = pt::getChainsWithCrosslinker(u, 2);
    REQUIRE(chains.size() == 1);
    CHECK(chains[0].getType() == pe::MoleculeType::FREE_CHAIN);
    CHECK(chains[0].getNrOfAtoms() == 1);
    CHECK(chains[0].getNrOfBonds() == 0);
    CHECK(chains[0].getAtomIdByIdx(0) == 1);

    const std::vector<pe::Molecule> allMols = pt::getMolecules(u);
    REQUIRE(allMols.size() == 2);
    const std::vector<pe::Molecule> nonXlinkMols = pt::getMolecules(u, 2);
    REQUIRE(nonXlinkMols.size() == 1);
    CHECK(nonXlinkMols[0].getAtomIdByIdx(0) == 1);
  }

  SECTION("0-bead crosslinker-crosslinker direct bond and parallel multi-edges")
  {
    const pe::Universe u = makeUniverse(pe::Box(10.0, 10.0, 10.0),
                                        { 10, 20 },
                                        { 2, 2 },
                                        { 1.0, 4.0 },
                                        { 0.0, 0.0 },
                                        { 0.0, 0.0 },
                                        { 10, 10 },
                                        { 20, 20 });

    const pt::StrandDecomposition decomp = pt::decomposeStrands(u, 2);
    REQUIRE(decomp.nrOfStrands() == 2);
    for (size_t s = 0; s < 2; ++s) {
      CHECK(decomp.strandTypes[s] == pe::MoleculeType::NETWORK_STRAND);
      CHECK(decomp.strandClosesLoop[s] == 0);
      REQUIRE(decomp.verticesOf(s).size() == 2);
      CHECK(u.getAtomIdByIdx(decomp.verticesOf(s)[0]) == 10);
      CHECK(u.getAtomIdByIdx(decomp.verticesOf(s)[1]) == 20);
      CHECK(decomp.edgesOf(s).size() == 1);
    }

    const std::vector<pe::Molecule> chains = pt::getChainsWithCrosslinker(u, 2);
    REQUIRE(chains.size() == 2);
    for (const pe::Molecule& chain : chains) {
      CHECK(chain.getType() == pe::MoleculeType::NETWORK_STRAND);
      CHECK(chain.getNrOfAtoms() == 2);
      CHECK(chain.getNrOfBonds() == 1);
    }
  }

  SECTION("0-bead crosslinker self-loop")
  {
    const pe::Universe u = makeUniverse(pe::Box(10.0, 10.0, 10.0),
                                        { 1 },
                                        { 2 },
                                        { 2.0 },
                                        { 3.0 },
                                        { 4.0 },
                                        { 1 },
                                        { 1 });

    const pt::StrandDecomposition decomp = pt::decomposeStrands(u, 2);
    REQUIRE(decomp.nrOfStrands() == 1);
    CHECK(decomp.strandTypes[0] == pe::MoleculeType::PRIMARY_LOOP);
    CHECK(decomp.strandClosesLoop[0] == 1);
    REQUIRE(decomp.verticesOf(0).size() == 1);
    CHECK(decomp.verticesOf(0)[0] == 0);
    CHECK(decomp.edgesOf(0).size() == 1);

    const std::vector<pe::Molecule> chains = pt::getChainsWithCrosslinker(u, 2);
    REQUIRE(chains.size() == 1);
    CHECK(chains[0].getType() == pe::MoleculeType::PRIMARY_LOOP);
    CHECK(chains[0].getNrOfAtoms() == 1);
    CHECK(chains[0].getNrOfBonds() == 1);
    CHECK(chains[0].getChainEnds(2, true).size() == 2);
    CHECK(chains[0].getChainEnds(2, false).size() == 1);
  }

  SECTION("1-bead and multi-bead primary loops")
  {
    // 1-bead primary loop: xlink 1 - bead 2 - xlink 1
    // 3-bead primary loop: xlink 10 - bead 11 - bead 12 - bead 13 - xlink 10
    const pe::Universe u = makeUniverse(pe::Box(20.0, 20.0, 20.0),
                                        { 1, 2, 10, 11, 12, 13 },
                                        { 2, 1, 2, 1, 1, 1 },
                                        { 0.0, 1.0, 5.0, 6.0, 7.0, 8.0 },
                                        { 0.0, 0.0, 0.0, 1.0, 0.0, -1.0 },
                                        { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                                        { 1, 2, 10, 11, 12, 13 },
                                        { 2, 1, 11, 12, 13, 10 });

    const pt::StrandDecomposition decomp = pt::decomposeStrands(u, 2);
    REQUIRE(decomp.nrOfStrands() == 2);

    CHECK(decomp.strandTypes[0] == pe::MoleculeType::PRIMARY_LOOP);
    CHECK(decomp.strandClosesLoop[0] == 1);
    CHECK(decomp.verticesOf(0).size() == 2);
    CHECK(decomp.edgesOf(0).size() == 2);

    CHECK(decomp.strandTypes[1] == pe::MoleculeType::PRIMARY_LOOP);
    CHECK(decomp.strandClosesLoop[1] == 1);
    CHECK(decomp.verticesOf(1).size() == 4);
    CHECK(decomp.edgesOf(1).size() == 4);

    const std::vector<pe::Molecule> chains = pt::getChainsWithCrosslinker(u, 2);
    REQUIRE(chains.size() == 2);
    CHECK(chains[0].getType() == pe::MoleculeType::PRIMARY_LOOP);
    CHECK(chains[0].getNrOfAtoms() == 2);
    CHECK(chains[0].getNrOfBonds() == 2);
    CHECK(chains[1].getType() == pe::MoleculeType::PRIMARY_LOOP);
    CHECK(chains[1].getNrOfAtoms() == 4);
    CHECK(chains[1].getNrOfBonds() == 4);
  }

  SECTION("Crosslinker-less rings: 1-bead self-loop, 2-bead parallel ring, "
          "and 4-bead ring")
  {
    const pe::Universe u = makeUniverse(pe::Box(20.0, 20.0, 20.0),
                                        { 1, 2, 3, 4, 5, 6, 7 },
                                        { 1, 1, 1, 1, 1, 1, 1 },
                                        { 0.0, 2.0, 3.0, 6.0, 7.0, 7.0, 6.0 },
                                        { 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0 },
                                        { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                                        { 1, 2, 3, 4, 5, 6, 7 },
                                        { 1, 3, 2, 5, 6, 7, 4 });

    const pt::StrandDecomposition decomp = pt::decomposeStrands(u, 2);
    REQUIRE(decomp.nrOfStrands() == 3);

    CHECK(decomp.strandTypes[0] == pe::MoleculeType::PRIMARY_LOOP);
    CHECK(decomp.strandClosesLoop[0] == 1);
    CHECK(decomp.verticesOf(0).size() == 1);
    CHECK(decomp.edgesOf(0).size() == 1);

    CHECK(decomp.strandTypes[1] == pe::MoleculeType::PRIMARY_LOOP);
    CHECK(decomp.strandClosesLoop[1] == 1);
    CHECK(decomp.verticesOf(1).size() == 2);
    CHECK(decomp.edgesOf(1).size() == 2);

    CHECK(decomp.strandTypes[2] == pe::MoleculeType::PRIMARY_LOOP);
    CHECK(decomp.strandClosesLoop[2] == 1);
    CHECK(decomp.verticesOf(2).size() == 4);
    CHECK(decomp.edgesOf(2).size() == 4);

    const std::vector<pe::Molecule> chains = pt::getChainsWithCrosslinker(u, 2);
    REQUIRE(chains.size() == 3);
    for (const pe::Molecule& chain : chains) {
      CHECK(chain.getType() == pe::MoleculeType::PRIMARY_LOOP);
    }
  }

  SECTION("Degree > 2 non-crosslinker hub acts as a junction")
  {
    // Atom 1 (type 1, degree 3) acts as a hub:
    // - 1 - 2 - 3 (crosslinker type 2) -> NETWORK_STRAND
    // - 1 - 4 - 5 (free end)           -> DANGLING_CHAIN
    // - 1 - 6 (0-bead dangling end)    -> DANGLING_CHAIN
    const pe::Universe u = makeUniverse(pe::Box(20.0, 20.0, 20.0),
                                        { 1, 2, 3, 4, 5, 6 },
                                        { 1, 1, 2, 1, 1, 1 },
                                        { 0.0, 1.0, 2.0, -1.0, -2.0, 0.0 },
                                        { 0.0, 0.0, 0.0, 0.0, 0.0, 1.0 },
                                        { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                                        { 1, 2, 1, 4, 1 },
                                        { 2, 3, 4, 5, 6 });

    const pt::StrandDecomposition decomp = pt::decomposeStrands(u, 2);
    REQUIRE(decomp.nrOfStrands() == 3);

    int nNetwork = 0;
    int nDangling = 0;
    for (size_t s = 0; s < decomp.nrOfStrands(); ++s) {
      CHECK(decomp.strandClosesLoop[s] == 0);
      if (decomp.strandTypes[s] == pe::MoleculeType::NETWORK_STRAND) {
        ++nNetwork;
        CHECK(decomp.verticesOf(s).size() == 3);
        CHECK(decomp.edgesOf(s).size() == 2);
      } else if (decomp.strandTypes[s] == pe::MoleculeType::DANGLING_CHAIN) {
        ++nDangling;
      } else {
        FAIL("Unexpected molecule type for hub-connected strand");
      }
    }
    CHECK(nNetwork == 1);
    CHECK(nDangling == 2);
  }

  SECTION("Dangling chains and free linear chains")
  {
    // Crosslinker 1 with dangling chain 1-2-3, plus free linear chain 4-5-6
    const pe::Universe u = makeUniverse(pe::Box(20.0, 20.0, 20.0),
                                        { 1, 2, 3, 4, 5, 6 },
                                        { 2, 1, 1, 1, 1, 1 },
                                        { 0.0, 1.0, 2.0, 5.0, 6.0, 7.0 },
                                        { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                                        { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                                        { 1, 2, 4, 5 },
                                        { 2, 3, 5, 6 });

    const std::vector<pe::Molecule> chains = pt::getChainsWithCrosslinker(u, 2);
    REQUIRE(chains.size() == 2);
    CHECK(chains[0].getType() == pe::MoleculeType::DANGLING_CHAIN);
    CHECK(chains[0].getNrOfAtoms() == 3);
    CHECK(chains[0].getNrOfBonds() == 2);

    CHECK(chains[1].getType() == pe::MoleculeType::FREE_CHAIN);
    CHECK(chains[1].getNrOfAtoms() == 3);
    CHECK(chains[1].getNrOfBonds() == 2);
  }
}

TEST_CASE(
  "toCrosslinkerUniverse matches getChainsWithCrosslinker on orthorhombic "
  "and triclinic boxes",
  "[topo][Decomposition]")
{
  const auto checkParity = [](const pe::Box& box, const bool isTriclinic) {
    // System:
    // - Crosslinker 1 (type 2) at (1, 1, 1)
    // - Crosslinker 2 (type 2) at (9, 1, 1) -> PBC-wrapped bond across y
    //   - Network strand 1 - 10 - 2 (beads: 10 at (1.0, 9.5, 1))
    //   - 0-bead primary loop 1 - 1
    //   - 1-bead primary loop 2 - 20 - 2 (bead 20 at (9.2, 2.5, 1))
    //   - Dangling chain 1 - 30 (bead 30 at (1.5, 2.0, 1))
    const pe::Universe u = makeUniverse(box,
                                        { 1, 2, 10, 20, 30 },
                                        { 2, 2, 1, 1, 1 },
                                        { 1.0, 9.0, 1.0, 9.2, 1.5 },
                                        { 1.0, 1.0, 9.5, 2.5, 2.0 },
                                        { 1.0, 1.0, 1.0, 1.0, 1.0 },
                                        { 1, 10, 1, 2, 20, 1 },
                                        { 10, 2, 1, 20, 2, 30 });

    const std::vector<pe::Molecule> chains = pt::getChainsWithCrosslinker(u, 2);
    const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
      pt::toCrosslinkerUniverse(u, 2);

    REQUIRE(cu.xlinkTypes.size() == 2);
    REQUIRE(cu.strandFrom.size() == chains.size());
    REQUIRE(cu.strandTo.size() == chains.size());
    REQUIRE(cu.beadsInStrand.size() == chains.size());
    REQUIRE(cu.beadDistanceInStrand.size() == chains.size());
    REQUIRE(cu.meanSquaredBeadDistanceInStrand.size() == chains.size());

    const pt::StrandDecomposition decomp = pt::decomposeStrands(u, 2);
    REQUIRE(decomp.nrOfStrands() == chains.size());

    int zeroBeadSelfLoopCount = 0;
    int primaryLoopTotal = 0;
    for (size_t s = 0; s < chains.size(); ++s) {
      const std::span<const pe::VertexIdx> verts = decomp.verticesOf(s);
      const pe::Molecule& chain = chains[s];
      const pe::MoleculeType molType = chain.getType();

      int expectedInternalBeads = 0;
      for (const int t : chain.getAtomTypes()) {
        if (t != 2) {
          ++expectedInternalBeads;
        }
      }
      CHECK(cu.beadsInStrand[s] == expectedInternalBeads);

      if (verts.size() == 1 && decomp.strandClosesLoop[s] != 0) {
        ++zeroBeadSelfLoopCount;
        CHECK(cu.meanSquaredBeadDistanceInStrand[s] == 1.0);
        CHECK(cu.beadDistanceInStrand[s] == 1.0);
      } else if (verts.size() >= 2) {
        double sumSq = 0.0;
        size_t nBonds = 0;
        for (size_t i = 0; i + 1 < verts.size(); ++i) {
          Eigen::Vector3d d = u.getPositionVectorForVertex(verts[i + 1]) -
                              u.getPositionVectorForVertex(verts[i]);
          box.handlePBC(d);
          sumSq += d.squaredNorm();
          ++nBonds;
        }
        if (decomp.strandClosesLoop[s] != 0) {
          Eigen::Vector3d d = u.getPositionVectorForVertex(verts.front()) -
                              u.getPositionVectorForVertex(verts.back());
          box.handlePBC(d);
          sumSq += d.squaredNorm();
          ++nBonds;
        }
        const double expectedB2 = sumSq / static_cast<double>(nBonds);
        CHECK_THAT(cu.meanSquaredBeadDistanceInStrand[s],
                   Catch::Matchers::WithinRel(expectedB2, 1e-12));
        CHECK_THAT(cu.beadDistanceInStrand[s],
                   Catch::Matchers::WithinRel(std::sqrt(expectedB2), 1e-12));
        if (isTriclinic && molType == pe::MoleculeType::NETWORK_STRAND) {
          // Verify triclinic shear changes PBC distance for boundary-crossing
          // bond (1 at (1,1,1) to 10 at (9.5,1,1)) compared to non-sheared
          Eigen::Vector3d d = u.getPositionVectorForVertex(verts[1]) -
                              u.getPositionVectorForVertex(verts[0]);
          box.handlePBC(d);
          CHECK(d.norm() > 1.5);
        }
      }

      if (molType == pe::MoleculeType::PRIMARY_LOOP) {
        ++primaryLoopTotal;
        CHECK(cu.strandFrom[s] >= 0);
        CHECK(cu.strandFrom[s] == cu.strandTo[s]);
        const std::vector<long int>& xlStrands =
          cu.strandsOfXlink[static_cast<size_t>(cu.strandFrom[s])];
        CHECK(std::count(xlStrands.begin(),
                         xlStrands.end(),
                         static_cast<long int>(s)) == 1);
      } else if (molType == pe::MoleculeType::NETWORK_STRAND) {
        CHECK(cu.strandFrom[s] >= 0);
        CHECK(cu.strandTo[s] >= 0);
        CHECK(cu.strandFrom[s] != cu.strandTo[s]);
      } else if (molType == pe::MoleculeType::DANGLING_CHAIN) {
        const bool oneEndpoint =
          (cu.strandFrom[s] >= 0 && cu.strandTo[s] < 0) ||
          (cu.strandTo[s] >= 0 && cu.strandFrom[s] < 0);
        CHECK(oneEndpoint);
      }
    }

    CHECK(zeroBeadSelfLoopCount == 1);
    CHECK(primaryLoopTotal == 2);
  };

  SECTION("Orthorhombic box")
  {
    const pe::Box ortho(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
    checkParity(ortho, false);
  }

  SECTION("Triclinic sheared box")
  {
    const pe::Box triclinic(0.0, 10.0, 0.0, 10.0, 0.0, 10.0, 3.0, 1.5, -2.0);
    REQUIRE(triclinic.isTriclinic());
    checkParity(triclinic, true);
  }
}

TEST_CASE("getClusters handles CoW fast path, stale/cross-cluster angles & "
          "dihedrals, self-loops, and custom attributes",
          "[topo][Decomposition]")
{
  SECTION("Single-cluster getClusters preserves topology, box, and properties")
  {
    pe::Universe u = makeUniverse(pe::Box(10.0, 10.0, 10.0),
                                  { 1, 2, 3, 4 },
                                  { 1, 1, 1, 1 },
                                  { 0.0, 1.0, 2.0, 3.0 },
                                  { 0.0, 0.0, 0.0, 0.0 },
                                  { 0.0, 0.0, 0.0, 0.0 },
                                  { 1, 2, 3 },
                                  { 2, 3, 4 });
    u.addAngles({ 1 }, { 2 }, { 3 }, { 7 });
    u.addDihedralAngles({ 1 }, { 2 }, { 3 }, { 4 }, { 9 });

    std::vector<pe::Universe> clusters = pt::getClusters(u);
    REQUIRE(clusters.size() == 1);
    CHECK(clusters[0] == u);
    CHECK(clusters[0].getNrOfAtoms() == 4);
    CHECK(clusters[0].getNrOfBonds() == 3);
    CHECK(clusters[0].getNrOfAngles() == 1);
    CHECK(clusters[0].getNrOfDihedralAngles() == 1);
    CHECK(clusters[0].getBox() == u.getBox());

    clusters[0].replaceAtomType(1, 9);
    CHECK(u.getAtom(1).getType() == 1);
  }

  SECTION("Single cluster with stale angle or dihedral filters stale entries")
  {
    pe::Universe u = makeUniverse(pe::Box(10.0, 10.0, 10.0),
                                  { 1, 2, 3, 4 },
                                  { 1, 1, 1, 1 },
                                  { 0.0, 1.0, 2.0, 3.0 },
                                  { 0.0, 0.0, 0.0, 0.0 },
                                  { 0.0, 0.0, 0.0, 0.0 },
                                  { 1, 2, 3 },
                                  { 2, 3, 4 });
    u.addAngles({ 1, 1 }, { 2, 2 }, { 3, 999 }, { 7, 8 });
    u.addDihedralAngles({ 1, 1 }, { 2, 2 }, { 3, 3 }, { 4, 888 }, { 9, 10 });

    const std::vector<pe::Universe> clusters = pt::getClusters(u);
    REQUIRE(clusters.size() == 1);
    REQUIRE(clusters[0].getNrOfAngles() == 1);
    CHECK(clusters[0].getAngles().to[0] == 3);
    CHECK(clusters[0].getAngles().type[0] == 7);
    REQUIRE(clusters[0].getNrOfDihedralAngles() == 1);
    CHECK(clusters[0].getDihedralAngles().to[0] == 4);
    CHECK(clusters[0].getDihedralAngles().type[0] == 9);
  }

  SECTION("Multi-cluster splits atoms, bonds, self-loops, custom attributes, "
          "and filters cross-cluster angles/dihedrals")
  {
    pe::Universe base(15.0, 15.0, 15.0);
    std::unordered_map<std::string, std::vector<double>> vertexExtra;
    vertexExtra["charge"] = { 0.1, 0.2, 0.3, 0.4, -0.5, -0.6, -0.7, -0.8 };
    base.addAtoms({ 10, 20, 30, 40, 50, 60, 70, 80 },
                  { 1, 2, 1, 1, 1, 2, 1, 1 },
                  { 0.0, 1.0, 2.0, 3.0, 5.0, 6.0, 7.0, 8.0 },
                  { 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0 },
                  { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                  { 0, 0, 0, 0, 0, 0, 0, 0 },
                  { 0, 0, 0, 0, 0, 0, 0, 0 },
                  { 0, 0, 0, 0, 0, 0, 0, 0 },
                  vertexExtra);
    // Cluster 0: 10-20-30-40 + self-loop (20,20) -> 4 edges
    // Cluster 1: 50-60-70-80 -> 3 edges
    base.addBonds({ 10, 20, 30, 20, 50, 60, 70 },
                  { 20, 30, 40, 20, 60, 70, 80 },
                  { 1, 1, 1, 3, 2, 2, 2 });
    // Intra-cluster A, cross-cluster A-B, stale A-999
    base.addAngles(
      { 10, 10, 10 }, { 20, 20, 20 }, { 30, 50, 999 }, { 11, 12, 13 });
    // Intra-cluster B, cross-cluster A-B, stale B-999
    base.addDihedralAngles({ 50, 30, 50 },
                           { 60, 40, 60 },
                           { 70, 50, 70 },
                           { 80, 60, 999 },
                           { 21, 22, 23 });

    const pe::Universe& u = base;

    const std::vector<pe::Universe> clusters = pt::getClusters(u);
    REQUIRE(clusters.size() == 2);
    CHECK(pt::getNrOfClusters(u) == 2);
    const std::vector<size_t> sizes = pt::getClusterSizes(u);
    REQUIRE(sizes.size() == 2);
    CHECK(sizes[0] == 4);
    CHECK(sizes[1] == 4);

    // Cluster 0 checks
    const pe::Universe& c0 = clusters[0];
    CHECK(c0.getNrOfAtoms() == 4);
    CHECK(c0.getNrOfBonds() == 4); // includes self-loop (20, 20)
    REQUIRE(c0.vertexPropertyExists("charge"));
    CHECK(c0.getPropertyValues<double>("charge") ==
          std::vector<double>({ 0.1, 0.2, 0.3, 0.4 }));
    CHECK(c0.getBonds().type == std::vector<int>({ 1, 1, 1, 3 }));
    REQUIRE(c0.getNrOfAngles() == 1);
    CHECK(c0.getAngles().type[0] == 11);
    CHECK(c0.getNrOfDihedralAngles() == 0);

    // Cluster 1 checks
    const pe::Universe& c1 = clusters[1];
    CHECK(c1.getNrOfAtoms() == 4);
    CHECK(c1.getNrOfBonds() == 3);
    REQUIRE(c1.vertexPropertyExists("charge"));
    CHECK(c1.getPropertyValues<double>("charge") ==
          std::vector<double>({ -0.5, -0.6, -0.7, -0.8 }));
    CHECK(c1.getBonds().type == std::vector<int>({ 2, 2, 2 }));
    CHECK(c1.getNrOfAngles() == 0);
    REQUIRE(c1.getNrOfDihedralAngles() == 1);
    CHECK(c1.getDihedralAngles().type[0] == 21);
  }
}

TEST_CASE("contractVerticesAlongBondType handles linear chains, self-loops, "
          "parallel edges, and non-contracted self-loop preservation",
          "[topo][Decomposition]")
{
  SECTION("Linear chain contraction along bondType = 1")
  {
    pe::Universe u = makeUniverse(pe::Box(10.0, 10.0, 10.0),
                                  { 1, 2, 3, 4 },
                                  { 1, 1, 1, 1 },
                                  { 0.0, 1.0, 2.0, 3.0 },
                                  { 0.0, 0.0, 0.0, 0.0 },
                                  { 0.0, 0.0, 0.0, 0.0 },
                                  { 1, 2, 3 },
                                  { 2, 3, 4 },
                                  { 1, 2, 1 });
    u.addAngles({ 1 }, { 2 }, { 3 }, { 1 });

    const pe::Universe contracted = pt::contractVerticesAlongBondType(u, 1);
    CHECK(contracted.getNrOfAtoms() == 2);
    CHECK(contracted.containsAtomWithId(1));
    CHECK(contracted.containsAtomWithId(3));
    CHECK(contracted.getNrOfBonds() == 1);
    const pe::BondList bonds = contracted.getBonds();
    REQUIRE(bonds.size() == 1);
    CHECK(bonds.from[0] == 1);
    CHECK(bonds.to[0] == 3);
    CHECK(bonds.type[0] == 2);
    CHECK(contracted.getNrOfAngles() == 0);
  }

  SECTION("Self-loop of contracted bondType terminates and contracts cleanly")
  {
    const pe::Universe u = makeUniverse(pe::Box(10.0, 10.0, 10.0),
                                        { 1, 2 },
                                        { 1, 1 },
                                        { 0.0, 1.0 },
                                        { 0.0, 0.0 },
                                        { 0.0, 0.0 },
                                        { 1, 1 },
                                        { 1, 2 },
                                        { 1, 2 });

    const pe::Universe contracted = pt::contractVerticesAlongBondType(u, 1);
    CHECK(contracted.getNrOfAtoms() == 2);
    REQUIRE(contracted.getNrOfBonds() == 1);
    const pe::BondList bonds = contracted.getBonds();
    CHECK(bonds.from[0] == 1);
    CHECK(bonds.to[0] == 2);
    CHECK(bonds.type[0] == 2);
  }

  SECTION(
    "Parallel edges of contracted bondType collapse without infinite loop")
  {
    const pe::Universe u = makeUniverse(pe::Box(10.0, 10.0, 10.0),
                                        { 1, 2, 3 },
                                        { 1, 1, 1 },
                                        { 0.0, 1.0, 2.0 },
                                        { 0.0, 0.0, 0.0 },
                                        { 0.0, 0.0, 0.0 },
                                        { 1, 1, 2 },
                                        { 2, 2, 3 },
                                        { 1, 1, 2 });

    const pe::Universe contracted = pt::contractVerticesAlongBondType(u, 1);
    CHECK(contracted.getNrOfAtoms() == 2);
    CHECK(contracted.containsAtomWithId(1));
    CHECK(contracted.containsAtomWithId(3));
    REQUIRE(contracted.getNrOfBonds() == 1);
    const pe::BondList bonds = contracted.getBonds();
    CHECK(bonds.from[0] == 1);
    CHECK(bonds.to[0] == 3);
    CHECK(bonds.type[0] == 2);
  }

  SECTION("Non-bondType self-loop on a contracted vertex is preserved on the "
          "surviving representative")
  {
    const pe::Universe u = makeUniverse(pe::Box(10.0, 10.0, 10.0),
                                        { 1, 2, 3 },
                                        { 1, 1, 1 },
                                        { 0.0, 1.0, 2.0 },
                                        { 0.0, 0.0, 0.0 },
                                        { 0.0, 0.0, 0.0 },
                                        { 1, 2, 2 },
                                        { 2, 2, 3 },
                                        { 1, 2, 3 });

    const pe::Universe contracted = pt::contractVerticesAlongBondType(u, 1);
    CHECK(contracted.getNrOfAtoms() == 2);
    CHECK(contracted.containsAtomWithId(1));
    CHECK(contracted.containsAtomWithId(3));
    REQUIRE(contracted.getNrOfBonds() == 2);
    const pe::BondList bonds = contracted.getBonds();
    // Self-loop (2, 2) of type 2 maps onto surviving representative 1
    CHECK(bonds.from[0] == 1);
    CHECK(bonds.to[0] == 1);
    CHECK(bonds.type[0] == 2);
    // Edge (2, 3) of type 3 maps to (1, 3)
    CHECK(bonds.from[1] == 1);
    CHECK(bonds.to[1] == 3);
    CHECK(bonds.type[1] == 3);
  }
}

TEST_CASE("getNetworkOfCrosslinker supports 64-bit AtomIds, primary loops, "
          "multi-edges, and zeroes image flags",
          "[topo][Decomposition]")
{
  const pe::AtomId xl1 = 5000000001LL;
  const pe::AtomId xl2 = 5000000002LL;
  const pe::AtomId b1 = 5000000010LL;
  const pe::AtomId b2 = 5000000011LL;
  const pe::AtomId b3 = 5000000012LL;
  const pe::AtomId bDangle = 5000000013LL;

  pe::Universe u(20.0, 20.0, 20.0);
  u.addAtoms({ xl1, xl2, b1, b2, b3, bDangle },
             { 2, 2, 1, 1, 1, 1 },
             { 1.0, 5.0, 1.5, 2.5, 3.5, 5.5 },
             { 2.0, 6.0, 2.5, 3.5, 4.5, 6.5 },
             { 3.0, 7.0, 3.5, 4.5, 5.5, 7.5 },
             { 1, -2, 0, 0, 0, 0 },
             { -3, 4, 0, 0, 0, 0 },
             { 2, -1, 0, 0, 0, 0 });
  // - Primary loop on xl1 via b1: xl1 - b1 - xl1
  // - 0-bead primary self-loop on xl2: xl2 - xl2
  // - Multi-edge 1 (0-bead): xl1 - xl2
  // - Multi-edge 2 (2-bead): xl1 - b2 - b3 - xl2
  // - Dangling end: xl2 - bDangle (should NOT create a bond in net)
  u.addBonds({ xl1, b1, xl2, xl1, xl1, b2, b3, xl2 },
             { b1, xl1, xl2, xl2, b2, b3, xl2, bDangle });

  const pe::Universe net = pt::getNetworkOfCrosslinker(u, 2);
  REQUIRE(net.getNrOfAtoms() == 2);
  CHECK(net.containsAtomWithId(xl1));
  CHECK(net.containsAtomWithId(xl2));

  for (const pe::Atom& atom : net.getAtoms()) {
    CHECK(atom.getType() == 2);
    CHECK(atom.getNX() == 0);
    CHECK(atom.getNY() == 0);
    CHECK(atom.getNZ() == 0);
  }
  CHECK(net.getAtom(xl1).getX() == 1.0);
  CHECK(net.getAtom(xl1).getY() == 2.0);
  CHECK(net.getAtom(xl1).getZ() == 3.0);
  CHECK(net.getAtom(xl2).getX() == 5.0);
  CHECK(net.getAtom(xl2).getY() == 6.0);
  CHECK(net.getAtom(xl2).getZ() == 7.0);

  REQUIRE(net.getNrOfBonds() == 4);
  const pe::BondList bonds = net.getBonds();
  std::map<std::pair<pe::AtomId, pe::AtomId>, int> bondCounts;
  for (size_t i = 0; i < bonds.size(); ++i) {
    const pe::AtomId a = std::min(bonds.from[i], bonds.to[i]);
    const pe::AtomId b = std::max(bonds.from[i], bonds.to[i]);
    ++bondCounts[{ a, b }];
  }
  CHECK(bondCounts[{ xl1, xl1 }] == 1);
  CHECK(bondCounts[{ xl2, xl2 }] == 1);
  CHECK(bondCounts[{ xl1, xl2 }] == 2);
}
