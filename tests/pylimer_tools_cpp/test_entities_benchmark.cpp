#include "../../src/pylimer_tools_cpp/calc/InternalCoordinates.h"
#include "../../src/pylimer_tools_cpp/calc/UniverseStats.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPNetwork.h"
#include "../../src/pylimer_tools_cpp/topo/ActiveNetwork.h"
#include "../../src/pylimer_tools_cpp/topo/Decomposition.h"
#include "../../src/pylimer_tools_cpp/topo/LoopAnalysis.h"

#include <catch2/benchmark/catch_benchmark_all.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

namespace pe = pylimer_tools::entities;
namespace pt = pylimer_tools::topo;
namespace pc = pylimer_tools::calc;
namespace pcm = pylimer_tools::sim::mehp;

namespace {

struct SyntheticNetworkInput
{
  pe::Box box;
  std::vector<pe::AtomId> ids;
  std::vector<int> types;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<int> nx;
  std::vector<int> ny;
  std::vector<int> nz;
  std::vector<pe::AtomId> bondFrom;
  std::vector<pe::AtomId> bondTo;
  std::vector<int> bondTypes;
  pe::AtomId loopStartId = 1;
  pe::AtomId loopStepId = 2;
};

SyntheticNetworkInput
buildSyntheticPolymerNetwork(const size_t nCrosslinkers,
                             const size_t nChains,
                             const size_t beadsPerChain,
                             const double boxLen)
{
  SyntheticNetworkInput data{ pe::Box(boxLen, boxLen, boxLen),
                              {},
                              {},
                              {},
                              {},
                              {},
                              {},
                              {},
                              {},
                              {},
                              {},
                              {},
                              1,
                              2 };

  const size_t nAtoms = nCrosslinkers + nChains * beadsPerChain;
  const size_t nBonds = nChains * (beadsPerChain + 1);
  data.ids.reserve(nAtoms);
  data.types.reserve(nAtoms);
  data.x.reserve(nAtoms);
  data.y.reserve(nAtoms);
  data.z.reserve(nAtoms);
  data.nx.assign(nAtoms, 0);
  data.ny.assign(nAtoms, 0);
  data.nz.assign(nAtoms, 0);
  data.bondFrom.reserve(nBonds);
  data.bondTo.reserve(nBonds);
  data.bondTypes.assign(nBonds, 1);

  std::mt19937_64 rng(42);
  std::uniform_real_distribution<double> posDist(0.0, boxLen);
  std::normal_distribution<double> stepDist(0.0, 0.55);

  for (size_t i = 0; i < nCrosslinkers; ++i) {
    data.ids.push_back(static_cast<pe::AtomId>(i + 1));
    data.types.push_back(2);
    data.x.push_back(posDist(rng));
    data.y.push_back(posDist(rng));
    data.z.push_back(posDist(rng));
  }

  std::vector<size_t> stubs;
  stubs.reserve(2 * nChains);
  for (size_t i = 0; i < 2 * nChains; ++i) {
    stubs.push_back(i % nCrosslinkers);
  }
  std::shuffle(stubs.begin(), stubs.end(), rng);

  pe::AtomId nextId = static_cast<pe::AtomId>(nCrosslinkers + 1);
  for (size_t c = 0; c < nChains; ++c) {
    const size_t xlA = stubs[2 * c];
    const size_t xlB = stubs[2 * c + 1];
    const pe::AtomId idA = static_cast<pe::AtomId>(xlA + 1);
    const pe::AtomId idB = static_cast<pe::AtomId>(xlB + 1);

    double cx = data.x[xlA];
    double cy = data.y[xlA];
    double cz = data.z[xlA];

    pe::AtomId prevId = idA;
    for (size_t b = 0; b < beadsPerChain; ++b) {
      const pe::AtomId beadId = nextId++;
      cx = std::fmod(cx + stepDist(rng), boxLen);
      cy = std::fmod(cy + stepDist(rng), boxLen);
      cz = std::fmod(cz + stepDist(rng), boxLen);
      if (cx < 0.0) {
        cx += boxLen;
      }
      if (cy < 0.0) {
        cy += boxLen;
      }
      if (cz < 0.0) {
        cz += boxLen;
      }
      data.ids.push_back(beadId);
      data.types.push_back(1);
      data.x.push_back(cx);
      data.y.push_back(cy);
      data.z.push_back(cz);

      data.bondFrom.push_back(prevId);
      data.bondTo.push_back(beadId);
      if (c == 0 && b == 0) {
        data.loopStartId = idA;
        data.loopStepId = beadId;
      }
      prevId = beadId;
    }
    data.bondFrom.push_back(prevId);
    data.bondTo.push_back(idB);
  }

  return data;
}

} // namespace

TEST_CASE("Entity SoA + CSR and decomposed module benchmarks",
          "[!benchmark][entities]")
{
  constexpr size_t kNCrosslinkers = 1000;
  constexpr size_t kNChains = 2000;
  constexpr size_t kBeadsPerChain = 50;
  constexpr double kBoxLen = 40.0;

  const SyntheticNetworkInput input = buildSyntheticPolymerNetwork(
    kNCrosslinkers, kNChains, kBeadsPerChain, kBoxLen);

  pe::Universe universe(input.box);
  universe.addAtoms(input.ids,
                    input.types,
                    input.x,
                    input.y,
                    input.z,
                    input.nx,
                    input.ny,
                    input.nz);
  universe.addBonds(input.bondFrom, input.bondTo, input.bondTypes);
  universe.setMasses({ { 1, 1.0 }, { 2, 1.0 } });

  REQUIRE(universe.getNrOfAtoms() ==
          kNCrosslinkers + kNChains * kBeadsPerChain);
  REQUIRE(universe.getNrOfBonds() == kNChains * (kBeadsPerChain + 1));

  BENCHMARK("Universe addAtoms + addBonds (101k atoms)")
  {
    pe::Universe u(input.box);
    u.addAtoms(input.ids,
               input.types,
               input.x,
               input.y,
               input.z,
               input.nx,
               input.ny,
               input.nz);
    u.addBonds(input.bondFrom, input.bondTo, input.bondTypes);
    return u.getNrOfBonds();
  };

  BENCHMARK_ADVANCED("BondGraph CSR build (101k atoms)")
  (Catch::Benchmark::Chronometer meter)
  {
    pe::BondGraph bgCopy(universe.graph());
    meter.measure([&bgCopy]() {
      bgCopy.invalidateCsr();
      bgCopy.ensureCsr();
      return bgCopy.degree(0);
    });
  };

  universe.graph().ensureCsr();

  BENCHMARK("Universe CoW copy (101k atoms)")
  {
    pe::Universe copy(universe);
    return copy.getNrOfAtoms();
  };

  BENCHMARK("topo::decomposeStrands (101k atoms)")
  {
    const pt::StrandDecomposition decomp = pt::decomposeStrands(universe, 2);
    return decomp.nrOfStrands();
  };

  BENCHMARK("topo::getChainsWithCrosslinker (101k atoms)")
  {
    const std::vector<pe::Molecule> chains =
      pt::getChainsWithCrosslinker(universe, 2);
    return chains.size();
  };

  BENCHMARK("topo::toCrosslinkerUniverse (101k atoms)")
  {
    const pcm::CrosslinkerUniverse cu = pt::toCrosslinkerUniverse(universe, 2);
    return cu.strandFrom.size();
  };

  BENCHMARK("topo::identifyActiveAtoms (101k atoms)")
  {
    const std::vector<bool> active = pt::identifyActiveAtoms(universe, 2);
    return active.size();
  };

  BENCHMARK("topo::getClusters (101k atoms)")
  {
    const std::vector<pe::Universe> clusters = pt::getClusters(universe);
    return clusters.size();
  };

  BENCHMARK("calc::computeBondLengthStats (101k atoms)")
  {
    const pylimer_tools::utils::BondLengthStats stats =
      pc::computeBondLengthStats(universe);
    return stats.meanBondLength;
  };

  BENCHMARK("calc::computeEndToEndStats (101k atoms)")
  {
    universe.clearCaches();
    const pylimer_tools::utils::EndToEndStats stats =
      pc::computeEndToEndStats(universe, 2);
    return stats.meanSquaredEndToEndDistance;
  };

  BENCHMARK("calc::detectAngles (101k atoms)")
  {
    const pe::AngleList angles = pc::detectAngles(universe);
    return angles.size();
  };

  BENCHMARK("calc::detectDihedralAngles (101k atoms)")
  {
    const pe::DihedralList dihedrals = pc::detectDihedralAngles(universe);
    return dihedrals.size();
  };

  BENCHMARK("topo::hasInfiniteStrand (101k atoms)")
  {
    return pt::hasInfiniteStrand(universe, 2, -1);
  };

  BENCHMARK("topo::findMinimalOrderLoopFrom (101k atoms)")
  {
    const std::vector<pe::Atom> loop = pt::findMinimalOrderLoopFrom(
      universe, input.loopStartId, input.loopStepId, 200, true);
    return loop.size();
  };

  BENCHMARK("MEHPNetwork::fromUniverse (101k atoms)")
  {
    const pcm::MEHPNetwork net = pcm::MEHPNetwork::fromUniverse(universe);
    return net.nrOfSprings;
  };
}
