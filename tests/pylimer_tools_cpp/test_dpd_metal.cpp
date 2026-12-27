#include "../../src/pylimer_tools_cpp/calc/UniverseStats.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/sim/DPDSimulator.h"
#include "../../src/pylimer_tools_cpp/sim/MetalDPDBackend.h"
#include "catch_helpers.h"
#include <algorithm>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace pe = pylimer_tools::entities;
namespace ps = pylimer_tools::sim;
namespace pu = pylimer_tools::utils;
namespace pcd = pylimer_tools::sim::dpd;

namespace {

pe::Universe
loadUniverseFixture(const std::string& relativePath,
                    const std::vector<pu::AtomStyle>& atomStyles)
{
  const std::string fixturesDir = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(fixturesDir));
  const std::string inputFile = fixturesDir + relativePath;
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSequence;
  if (!atomStyles.empty()) {
    universeSequence.setDataFileAtomStyle(atomStyles);
  }
  universeSequence.initializeFromDataSequence({ { inputFile } });
  REQUIRE(universeSequence.getLength() == 1);
  return universeSequence.atIndex(0);
}

pe::Universe
loadMelt83Universe()
{
  return loadUniverseFixture(
    "/structure/melt_83_a_100.structure.out",
    { pu::AtomStyle::HYBRID, pu::AtomStyle::BOND, pu::AtomStyle::EDPD });
}

void
checkVectorMatchesFp32(const Eigen::VectorXd& actual,
                       const Eigen::VectorXd& expected,
                       const double relTol = 1e-3,
                       const double absTol = 5e-4)
{
  REQUIRE(actual.size() == expected.size());
  for (Eigen::Index i = 0; i < actual.size(); ++i) {
    const double diff = std::abs(actual(i) - expected(i));
    const double scale = std::max(std::abs(actual(i)), std::abs(expected(i)));
    const double tol = std::max(absTol, relTol * scale);
    INFO("Component index " << i << ": actual=" << actual(i)
                            << ", expected=" << expected(i) << ", diff=" << diff
                            << ", tol=" << tol);
    CHECK(diff <= tol);
  }
}

void
checkMatrix3MatchesFp32(const Eigen::Matrix3d& actual,
                        const Eigen::Matrix3d& expected,
                        const double relTol = 1e-3,
                        const double absTol = 1e-4)
{
  checkVectorMatchesFp32(
    actual.reshaped(), expected.reshaped(), relTol, absTol);
}

void
compareDeterministicForcesAndStress(pcd::DPDSimulator& simCpu,
                                    pcd::DPDSimulator& simMetal,
                                    const double relTol = 1e-3,
                                    const double absTol = 5e-4)
{
  simCpu.refreshCurrentState();
  simMetal.refreshCurrentState();
  checkMatrix3MatchesFp32(
    simMetal.getStressTensor(), simCpu.getStressTensor(), relTol, absTol);

  const Eigen::Index dof = simCpu.getCoordinates().size();
  Eigen::VectorXd forcesCpu = Eigen::VectorXd::Zero(dof);
  Eigen::VectorXd forcesMetal = Eigen::VectorXd::Zero(dof);
  Eigen::Matrix3d stressCpu = Eigen::Matrix3d::Zero();
  Eigen::Matrix3d stressMetal = Eigen::Matrix3d::Zero();
  pcd::DPDPerformanceTimer timerCpu;
  pcd::DPDPerformanceTimer timerMetal;

  const double pressureCpu = simCpu.computeForces(forcesCpu,
                                                  stressCpu,
                                                  simCpu.getCoordinates(),
                                                  simCpu.getVelocities(),
                                                  timerCpu);
  const double pressureMetal = simMetal.computeForces(forcesMetal,
                                                      stressMetal,
                                                      simMetal.getCoordinates(),
                                                      simMetal.getVelocities(),
                                                      timerMetal);

  checkVectorMatchesFp32(forcesMetal, forcesCpu, relTol, absTol);
  checkMatrix3MatchesFp32(stressMetal, stressCpu, relTol, absTol);
  const double pressureTol = std::max(
    absTol, relTol * std::max(std::abs(pressureMetal), std::abs(pressureCpu)));
  CHECK(std::abs(pressureMetal - pressureCpu) <= pressureTol);
}

Eigen::Vector3d
sumVelocities(const Eigen::VectorXd& velocities)
{
  Eigen::Vector3d total = Eigen::Vector3d::Zero();
  const Eigen::Index numAtoms = velocities.size() / 3;
  for (Eigen::Index i = 0; i < numAtoms; ++i) {
    total += velocities.segment<3>(3 * i);
  }
  return total;
}

pe::Universe
buildDenseGeneralBoxUniverse(const pe::Box& box, const std::string& seed)
{
  pe::Universe u(box);
  const Eigen::Matrix3d cell = box.getCellMatrix();

  // 4x4x4 lattice in fractional coordinates -> 64 atoms forming 16 4-bead
  // chains
  const int gridN = 4;
  std::vector<pe::AtomId> ids;
  std::vector<int> types;
  std::vector<double> xs;
  std::vector<double> ys;
  std::vector<double> zs;
  std::vector<int> zeros;
  ids.reserve(64);
  types.reserve(64);
  xs.reserve(64);
  ys.reserve(64);
  zs.reserve(64);
  zeros.reserve(64);

  pe::AtomId nextId = 1;
  for (int ix = 0; ix < gridN; ++ix) {
    for (int iy = 0; iy < gridN; ++iy) {
      for (int iz = 0; iz < gridN; ++iz) {
        // Fractional offsets placed densely so pairs interact across PBC faces
        const Eigen::Vector3d frac(
          (static_cast<double>(ix) + 0.03 * static_cast<double>(iy)) /
            static_cast<double>(gridN),
          (static_cast<double>(iy) + 0.02 * static_cast<double>(iz)) /
            static_cast<double>(gridN),
          (static_cast<double>(iz) + 0.02 * static_cast<double>(ix)) /
            static_cast<double>(gridN));
        const Eigen::Vector3d cart = box.getOrigin() + cell * frac;
        ids.push_back(nextId++);
        types.push_back(1);
        xs.push_back(cart.x());
        ys.push_back(cart.y());
        zs.push_back(cart.z());
        zeros.push_back(0);
      }
    }
  }

  u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);

  std::vector<pe::AtomId> bondFrom;
  std::vector<pe::AtomId> bondTo;
  for (pe::AtomId chain = 0; chain < 16; ++chain) {
    const pe::AtomId base = chain * 4 + 1;
    bondFrom.push_back(base);
    bondTo.push_back(base + 1);
    bondFrom.push_back(base + 1);
    bondTo.push_back(base + 2);
    bondFrom.push_back(base + 2);
    bondTo.push_back(base + 3);
  }
  u.addBonds(bondFrom, bondTo);
  u.resampleVelocities(0.0, 1.0, seed, false);
  return u;
}

pe::Universe
buildSyntheticMeltUniverse(const size_t numAtoms, const uint64_t seed)
{
  constexpr size_t chainLen = 100;
  REQUIRE(numAtoms % chainLen == 0);
  const size_t numChains = numAtoms / chainLen;
  const double boxL = std::cbrt(static_cast<double>(numAtoms) / 3.0);
  const pe::Box box(boxL, boxL, boxL);
  pe::Universe u(box);

  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> initCoordDist(0.0, boxL);
  std::normal_distribution<double> stepNormalDist(0.0, 1.0);

  std::vector<pe::AtomId> ids(numAtoms);
  std::vector<int> types(numAtoms, 1);
  std::vector<double> xs(numAtoms);
  std::vector<double> ys(numAtoms);
  std::vector<double> zs(numAtoms);
  std::vector<int> nxs(numAtoms);
  std::vector<int> nys(numAtoms);
  std::vector<int> nzs(numAtoms);

  const size_t numBonds = numChains * (chainLen - 1);
  std::vector<pe::AtomId> bondFrom;
  std::vector<pe::AtomId> bondTo;
  bondFrom.reserve(numBonds);
  bondTo.reserve(numBonds);

  size_t idx = 0;
  for (size_t c = 0; c < numChains; ++c) {
    double ux = initCoordDist(rng);
    double uy = initCoordDist(rng);
    double uz = initCoordDist(rng);

    for (size_t b = 0; b < chainLen; ++b) {
      if (b > 0) {
        double dx = stepNormalDist(rng);
        double dy = stepNormalDist(rng);
        double dz = stepNormalDist(rng);
        const double norm = std::sqrt(dx * dx + dy * dy + dz * dz);
        const double scale = (norm > 1e-12) ? (0.9 / norm) : 0.0;
        ux += dx * scale;
        uy += dy * scale;
        uz += dz * scale;
      }

      double wx = 0.0;
      double wy = 0.0;
      double wz = 0.0;
      int nx = 0;
      int ny = 0;
      int nz = 0;
      box.wrapCoordinatesWithImageFlags(ux, uy, uz, wx, wy, wz, nx, ny, nz);

      ids[idx] = static_cast<pe::AtomId>(idx + 1);
      xs[idx] = wx;
      ys[idx] = wy;
      zs[idx] = wz;
      nxs[idx] = nx;
      nys[idx] = ny;
      nzs[idx] = nz;

      if (b + 1 < chainLen) {
        bondFrom.push_back(static_cast<pe::AtomId>(idx + 1));
        bondTo.push_back(static_cast<pe::AtomId>(idx + 2));
      }
      ++idx;
    }
  }

  u.addAtoms(ids, types, xs, ys, zs, nxs, nys, nzs);
  u.addBonds(bondFrom, bondTo);
  return u;
}

struct BenchmarkStats
{
  double medianMsPerStep = 0.0;
  double meanMsPerStep = 0.0;
};

BenchmarkStats
computeBenchmarkStats(const std::vector<double>& samples)
{
  REQUIRE(!samples.empty());
  std::vector<double> sorted = samples;
  std::sort(sorted.begin(), sorted.end());
  const double mean = std::accumulate(sorted.begin(), sorted.end(), 0.0) /
                      static_cast<double>(sorted.size());
  const size_t mid = sorted.size() / 2;
  const double median = (sorted.size() % 2 == 1)
                          ? sorted[mid]
                          : 0.5 * (sorted[mid - 1] + sorted[mid]);
  return BenchmarkStats{ median, mean };
}

} // namespace

TEST_CASE("DPD Metal backend enum and AUTO selection behavior",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  // Small system (< 1000 atoms): AUTO should resolve to CPU
  const pe::Universe smallUniverse =
    buildSyntheticMeltUniverse(500, 20261217ULL);
  REQUIRE(smallUniverse.getNrOfAtoms() == 500);

  pcd::DPDSimulator simSmall(smallUniverse, 2, 9, false, "backend_enum_small");
  CHECK(simSmall.getBackend() == pcd::DPDBackend::CPU);
  CHECK(simSmall.getEffectiveBackend() == pcd::DPDBackend::CPU);

  simSmall.configBackend(pcd::DPDBackend::METAL);
  CHECK(simSmall.getBackend() == pcd::DPDBackend::METAL);
  CHECK(simSmall.getEffectiveBackend() == pcd::DPDBackend::METAL);

  simSmall.configBackend(pcd::DPDBackend::AUTO);
  CHECK(simSmall.getBackend() == pcd::DPDBackend::AUTO);
  CHECK(simSmall.getEffectiveBackend() == pcd::DPDBackend::CPU);

  simSmall.configBackend(pcd::DPDBackend::CPU);
  CHECK(simSmall.getBackend() == pcd::DPDBackend::CPU);
  CHECK(simSmall.getEffectiveBackend() == pcd::DPDBackend::CPU);

  // Threshold system (== 1000 atoms): AUTO should resolve to METAL
  const pe::Universe thresholdUniverse =
    buildSyntheticMeltUniverse(1000, 20261218ULL);
  REQUIRE(thresholdUniverse.getNrOfAtoms() == 1000);
  pcd::DPDSimulator simThreshold(
    thresholdUniverse, 2, 9, false, "backend_enum_threshold");
  simThreshold.configBackend(pcd::DPDBackend::AUTO);
  CHECK(simThreshold.getBackend() == pcd::DPDBackend::AUTO);
  CHECK(simThreshold.getEffectiveBackend() == pcd::DPDBackend::METAL);

  // Realistic melt (>= 1000 atoms, 8300 atoms): AUTO should resolve to METAL
  const pe::Universe meltUniverse = loadMelt83Universe();
  REQUIRE(meltUniverse.getNrOfAtoms() >= 1000);
  pcd::DPDSimulator simMelt(meltUniverse, 2, 9, false, "backend_enum_melt");
  simMelt.configBackend(pcd::DPDBackend::AUTO);
  CHECK(simMelt.getBackend() == pcd::DPDBackend::AUTO);
  CHECK(simMelt.getEffectiveBackend() == pcd::DPDBackend::METAL);
}

TEST_CASE("DPD Metal deterministic conservative forces and stress match CPU",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  const pe::Universe universe = loadMelt83Universe();
  pcd::DPDSimulator simCpu(universe, 2, 9, false, "metal_cons_seed");
  pcd::DPDSimulator simMetal(universe, 2, 9, false, "metal_cons_seed");
  simMetal.configBackend(pcd::DPDBackend::METAL);

  for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
    sim->configA(25.0);
    sim->configSpringConstant(0.0);
    sim->configSigma(0.0);
    sim->configGamma(0.0);
  }

  compareDeterministicForcesAndStress(simCpu, simMetal, 1e-3, 5e-4);
}

TEST_CASE("DPD Metal bond rest length, pair a_ij and virial modes match CPU",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  pe::Universe universe = loadMelt83Universe();
  // non-zero velocities, so that the dissipative forces enter the virial
  universe.resampleVelocities(0.0, 1.0, "metal_paper_opts_velocities");
  pcd::DPDSimulator simCpu(universe, 2, 9, false, "metal_paper_opts_seed");
  pcd::DPDSimulator simMetal(universe, 2, 9, false, "metal_paper_opts_seed");
  simMetal.configBackend(pcd::DPDBackend::METAL);
  REQUIRE(simCpu.createSlipSprings(200) > 0);
  REQUIRE(simMetal.createSlipSprings(200) > 0);

  const pcd::PairVirialContribution virial =
    GENERATE(pcd::PairVirialContribution::ALL_PAIR_FORCES,
             pcd::PairVirialContribution::CONSERVATIVE_ONLY);
  CAPTURE(static_cast<int>(virial));
  for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
    sim->configA(25.0);
    sim->configPairA(1, 1, 30.0);
    sim->configPairA(1, 2, 35.0);
    sim->configPairA(2, 2, 20.0);
    sim->configSpringConstant(20.0);
    sim->configBondRestLength(0.8);
    sim->configSigma(0.0);
    sim->configGamma(4.5);
    sim->configPairVirialContribution(virial);
  }

  compareDeterministicForcesAndStress(simCpu, simMetal, 1e-3, 5e-4);
}

TEST_CASE("DPD Metal harmonic bonds and PBC modes match CPU",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  SECTION("Realistic melt with pure harmonic bonds in both PBC modes")
  {
    const pe::Universe universe = loadMelt83Universe();
    for (const bool assumeLarge : { false, true }) {
      CAPTURE(assumeLarge);
      pcd::DPDSimulator simCpu(
        universe, 2, 9, false, "metal_bond_melt_seed", assumeLarge);
      pcd::DPDSimulator simMetal(
        universe, 2, 9, false, "metal_bond_melt_seed", assumeLarge);
      simMetal.configBackend(pcd::DPDBackend::METAL);

      for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
        sim->configA(0.0);
        sim->configSpringConstant(2.0);
        sim->configSigma(0.0);
        sim->configGamma(0.0);
      }

      compareDeterministicForcesAndStress(simCpu, simMetal, 1e-3, 1e-4);
    }
  }

  SECTION("Box-spanning bond (> L/2) preserves stretched length when "
          "assumeBoxLargeEnough=false and wraps when true")
  {
    // Initial bond length = 3.0 (< L/2 = 5.0), so bondBoxOffsets = 0.
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { 1.0, 4.0 },
               { 5.0, 5.0 },
               { 5.0, 5.0 },
               { 0, 0 },
               { 0, 0 },
               { 0, 0 });
    u.addBonds({ 1 }, { 2 });

    // Stretch coordinates to dx = 7.0 (> L/2 = 5.0)
    Eigen::VectorXd stretchedCoords(6);
    stretchedCoords << 1.0, 5.0, 5.0, 8.0, 5.0, 5.0;
    const Eigen::VectorXd zeroVel = Eigen::VectorXd::Zero(6);

    for (const bool assumeLarge : { false, true }) {
      CAPTURE(assumeLarge);
      pcd::DPDSimulator simCpu(
        u, 2, 9, false, "box_spanning_seed", assumeLarge);
      pcd::DPDSimulator simMetal(
        u, 2, 9, false, "box_spanning_seed", assumeLarge);
      simMetal.configBackend(pcd::DPDBackend::METAL);

      for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
        sim->configA(0.0);
        sim->configSpringConstant(2.0);
        sim->configSigma(0.0);
        sim->configGamma(0.0);
      }

      Eigen::VectorXd forcesCpu = Eigen::VectorXd::Zero(6);
      Eigen::VectorXd forcesMetal = Eigen::VectorXd::Zero(6);
      Eigen::Matrix3d stressCpu = Eigen::Matrix3d::Zero();
      Eigen::Matrix3d stressMetal = Eigen::Matrix3d::Zero();
      pcd::DPDPerformanceTimer timerCpu;
      pcd::DPDPerformanceTimer timerMetal;

      const double pCpu = simCpu.computeForces(
        forcesCpu, stressCpu, stretchedCoords, zeroVel, timerCpu);
      const double pMetal = simMetal.computeForces(
        forcesMetal, stressMetal, stretchedCoords, zeroVel, timerMetal);

      checkVectorMatchesFp32(forcesMetal, forcesCpu, 1e-4, 1e-5);
      checkMatrix3MatchesFp32(stressMetal, stressCpu, 1e-4, 1e-5);
      CHECK(std::abs(pMetal - pCpu) <= 1e-5);

      if (!assumeLarge) {
        // Stretched dr = +7.0 => F0_x = +2.0 * 7.0 = +14.0, P_xx = -2*49/1000
        // (pressure tensor P = -sigma is negative in tension)
        CHECK(forcesMetal(0) == Catch::Approx(14.0).margin(1e-3));
        CHECK(forcesMetal(3) == Catch::Approx(-14.0).margin(1e-3));
        CHECK(stressMetal(0, 0) == Catch::Approx(-0.098).margin(1e-4));
      } else {
        // Minimum-image wraps +7.0 to -3.0 => F0_x = -6.0, P_xx = -2*9/1000
        CHECK(forcesMetal(0) == Catch::Approx(-6.0).margin(1e-3));
        CHECK(forcesMetal(3) == Catch::Approx(6.0).margin(1e-3));
        CHECK(stressMetal(0, 0) == Catch::Approx(-0.018).margin(1e-4));
      }
    }

    // Also test time integration across L/2 boundary using initial velocities
    pe::Universe uDyn(4.0, 4.0, 4.0);
    uDyn.addAtoms({ 1, 2 },
                  { 1, 1 },
                  { 1.25, 2.75 },
                  { 2.0, 2.0 },
                  { 2.0, 2.0 },
                  { 0, 0 },
                  { 0, 0 },
                  { 0, 0 },
                  { { "vx", { -6.0, 6.0 } },
                    { "vy", { 0.0, 0.0 } },
                    { "vz", { 0.0, 0.0 } } });
    uDyn.addBonds({ 1 }, { 2 });

    for (const bool assumeLarge : { false, true }) {
      CAPTURE(assumeLarge);
      pcd::DPDSimulator simCpu(
        uDyn, 2, 9, false, "dyn_spanning_seed", assumeLarge);
      pcd::DPDSimulator simMetal(
        uDyn, 2, 9, false, "dyn_spanning_seed", assumeLarge);
      simMetal.configBackend(pcd::DPDBackend::METAL);
      for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
        sim->configA(0.0);
        sim->configSpringConstant(2.0);
        sim->configSigma(0.0);
        sim->configGamma(0.0);
      }
      simCpu.runSimulation(4, false);
      simMetal.runSimulation(4, false);
      if (!assumeLarge) {
        // Bond stretches beyond L/2 = 2.0 during these 4 steps
        REQUIRE(simCpu.computeBondLength(0) > 2.0);
      } else {
        // Minimum-image wraps bond length below L/2 = 2.0
        REQUIRE(simCpu.computeBondLength(0) < 2.0);
      }
      checkVectorMatchesFp32(
        simMetal.getCoordinates(), simCpu.getCoordinates(), 1e-3, 1e-4);
      checkVectorMatchesFp32(
        simMetal.getVelocities(), simCpu.getVelocities(), 1e-3, 1e-4);
      checkMatrix3MatchesFp32(
        simMetal.getStressTensor(), simCpu.getStressTensor(), 1e-3, 1e-4);
    }
  }
}

TEST_CASE("DPD Metal bond duplication penalty zeroes duplicate slip-spring",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  // Chain 1--2--3 with a duplicate slip-spring on 1--2 (already covalently
  // bonded -> zero contribution) and an active slip-spring on 1--3.
  pe::Universe uWithDup(10.0, 10.0, 10.0);
  uWithDup.addAtoms({ 1, 2, 3 },
                    { 1, 1, 1 },
                    { 1.0, 2.5, 4.2 },
                    { 5.0, 5.4, 4.8 },
                    { 5.0, 5.0, 5.3 },
                    { 0, 0, 0 },
                    { 0, 0, 0 },
                    { 0, 0, 0 });
  uWithDup.addBonds(2, { 1, 2 }, { 2, 3 }, { 1, 1 });
  uWithDup.addBonds(2, { 1, 1 }, { 2, 3 }, { 9, 9 });

  pe::Universe uWithoutDup(10.0, 10.0, 10.0);
  uWithoutDup.addAtoms({ 1, 2, 3 },
                       { 1, 1, 1 },
                       { 1.0, 2.5, 4.2 },
                       { 5.0, 5.4, 4.8 },
                       { 5.0, 5.0, 5.3 },
                       { 0, 0, 0 },
                       { 0, 0, 0 },
                       { 0, 0, 0 });
  uWithoutDup.addBonds(2, { 1, 2 }, { 2, 3 }, { 1, 1 });
  uWithoutDup.addBonds(1, { 1 }, { 3 }, { 9 });

  pcd::DPDSimulator simCpuDup(uWithDup, 2, 9, false, "dup_penalty_seed");
  pcd::DPDSimulator simMetalDup(uWithDup, 2, 9, false, "dup_penalty_seed");
  pcd::DPDSimulator simMetalNoDup(uWithoutDup, 2, 9, false, "dup_penalty_seed");
  simMetalDup.configBackend(pcd::DPDBackend::METAL);
  simMetalNoDup.configBackend(pcd::DPDBackend::METAL);

  for (pcd::DPDSimulator* sim : { &simCpuDup, &simMetalDup, &simMetalNoDup }) {
    sim->configA(0.0);
    sim->configSpringConstant(2.0);
    sim->configSigma(0.0);
    sim->configGamma(0.0);
  }

  compareDeterministicForcesAndStress(simCpuDup, simMetalDup, 1e-4, 1e-5);
  compareDeterministicForcesAndStress(simMetalNoDup, simMetalDup, 1e-5, 1e-6);
}

TEST_CASE(
  "DPD Metal deterministic dissipative drag with velocities matches CPU",
  "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  pe::Universe universe = loadMelt83Universe();
  universe.resampleVelocities(0.0, 1.0, "metal_drag_vel_seed", false);

  pcd::DPDSimulator simCpu(universe, 2, 9, false, "metal_drag_seed");
  pcd::DPDSimulator simMetal(universe, 2, 9, false, "metal_drag_seed");
  simMetal.configBackend(pcd::DPDBackend::METAL);

  for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
    sim->configA(25.0);
    sim->configSpringConstant(2.0);
    sim->configSigma(0.0);
    sim->configGamma(4.5);
  }

  compareDeterministicForcesAndStress(simCpu, simMetal, 1e-3, 5e-4);
}

TEST_CASE("DPD Metal sheared and general triclinic boxes match CPU",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  SECTION("Simple-sheared box (shear=0.7, XY) on melt_83_a_100")
  {
    pe::Universe universe = loadMelt83Universe();
    universe.resampleVelocities(0.0, 1.0, "shear_vel_seed", false);

    pcd::DPDSimulator simCpu(universe, 2, 9, false, "shear_xy_seed");
    const pe::Box shearedBox =
      universe.getBox().withSimpleShear(0.7, pe::ShearPlane::XY);
    simCpu.deformBoxImmediately(shearedBox);

    pcd::DPDSimulator simMetal(simCpu);
    simMetal.configBackend(pcd::DPDBackend::METAL);

    for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
      sim->configA(25.0);
      sim->configSpringConstant(2.0);
      sim->configSigma(0.0);
      sim->configGamma(4.5);
    }

    compareDeterministicForcesAndStress(simCpu, simMetal, 1e-3, 5e-4);
  }

  SECTION("Simple-sheared box (shear=0.7, XY) synthetic dense system")
  {
    const pe::Box shearedBox =
      pe::Box(4.0, 4.0, 4.0).withSimpleShear(0.7, pe::ShearPlane::XY);
    const pe::Universe u =
      buildDenseGeneralBoxUniverse(shearedBox, "synth_shear_vel");

    pcd::DPDSimulator simCpu(u, 2, 9, false, "synth_shear_seed");
    pcd::DPDSimulator simMetal(u, 2, 9, false, "synth_shear_seed");
    simMetal.configBackend(pcd::DPDBackend::METAL);

    for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
      sim->configA(25.0);
      sim->configSpringConstant(2.0);
      sim->configSigma(0.0);
      sim->configGamma(4.5);
    }

    compareDeterministicForcesAndStress(simCpu, simMetal, 1e-3, 1e-4);
  }

  SECTION("General non-orthogonal cell matrix box")
  {
    Eigen::Matrix3d cellMat;
    cellMat << 3.6, 0.7, 0.4, 0.5, 3.8, 0.6, 0.3, 0.4, 3.7;
    const pe::Box generalBox(cellMat);
    const pe::Universe u =
      buildDenseGeneralBoxUniverse(generalBox, "general_box_vel");

    for (const bool assumeLarge : { false, true }) {
      CAPTURE(assumeLarge);
      pcd::DPDSimulator simCpu(u, 2, 9, false, "general_box_seed", assumeLarge);
      pcd::DPDSimulator simMetal(
        u, 2, 9, false, "general_box_seed", assumeLarge);
      simMetal.configBackend(pcd::DPDBackend::METAL);

      for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
        sim->configA(25.0);
        sim->configSpringConstant(2.0);
        sim->configSigma(0.0);
        sim->configGamma(4.5);
      }

      compareDeterministicForcesAndStress(simCpu, simMetal, 1e-3, 1e-4);
    }
  }
}

TEST_CASE("DPD Metal conserves linear momentum with stochastic thermostat",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  const pe::Universe universe = loadMelt83Universe();
  pcd::DPDSimulator sim(universe, 2, 9, false, "metal_momentum_seed");
  sim.configBackend(pcd::DPDBackend::METAL);
  sim.configA(25.0);
  sim.configSigma(3.0);
  sim.configSpringConstant(2.0);

  const Eigen::Vector3d initialMomentum = sumVelocities(sim.getVelocities());
  REQUIRE(initialMomentum.norm() < 1e-12);

  REQUIRE_NOTHROW(sim.runSimulation(100, false));
  REQUIRE_NOTHROW(sim.validateState());

  const Eigen::Vector3d finalMomentum = sumVelocities(sim.getVelocities());
  const Eigen::Vector3d deltaMomentum = finalMomentum - initialMomentum;
  CHECK(std::abs(deltaMomentum.x()) < 1e-3);
  CHECK(std::abs(deltaMomentum.y()) < 1e-3);
  CHECK(std::abs(deltaMomentum.z()) < 1e-3);
}

TEST_CASE("DPD Metal equilibrium thermodynamics and validation pass",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  const pe::Universe universe = loadMelt83Universe();
  pcd::DPDSimulator sim(universe, 2, 9, false, "metal_thermo_seed");
  sim.configBackend(pcd::DPDBackend::METAL);
  sim.configA(25.0);
  sim.configSigma(3.0);
  sim.configSpringConstant(2.0);

  REQUIRE_NOTHROW(sim.runSimulation(150, false));
  CHECK_THAT(sim.getTemperature(), Catch::Matchers::WithinAbs(1.0, 0.35));
  CHECK_THAT(sim.getStressTensor().trace() / 3.0,
             Catch::Matchers::WithinAbs(20.8, 1.5));
  CHECK_NOTHROW(sim.validateState());
  CHECK_NOTHROW(sim.validateNeighbourlist(1.0));
}

TEST_CASE("DPD Metal supports slip-spring MC, bond formation, deformation, "
          "outputs, copy, and restart",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  SECTION("Slip-spring Monte Carlo moves with withMC=true")
  {
    const pe::Universe universe = loadMelt83Universe();
    pcd::DPDSimulator sim(universe, 2, 9, false, "metal_mc_seed");
    sim.configBackend(pcd::DPDBackend::METAL);
    sim.configA(25.0);
    sim.configSigma(3.0);
    sim.configSpringConstant(2.0);
    sim.configSlipspringLowCutoff(0.5);
    sim.configSlipspringHighCutoff(2.0);
    sim.configNumStepsDPD(25);
    sim.configNumStepsMC(25);

    const int created = sim.createSlipSprings(100, 2);
    REQUIRE(created > 0);
    CHECK_NOTHROW(sim.validateState());

    sim.configShiftOneAtATime(false);
    sim.configShiftPossibilityEmpty(true);
    REQUIRE_NOTHROW(sim.runSimulation(30, true));
    CHECK(sim.getNumShifts() > 0);
    CHECK_NOTHROW(sim.validateState());

    sim.configShiftOneAtATime(true);
    sim.configShiftPossibilityEmpty(false);
    REQUIRE_NOTHROW(sim.runSimulation(30, true));
    CHECK_NOTHROW(sim.validateState());
    CHECK_NOTHROW(sim.validateNeighbourlist(1.0));
  }

  SECTION("Zero covalent bonds with slip-springs, duplicate slip-spring, and "
          "deformation matches CPU")
  {
    pe::Universe uSlipOnly(10.0, 10.0, 10.0);
    uSlipOnly.addAtoms({ 1, 2, 3, 4 },
                       { 2, 2, 2, 2 },
                       { 1.0, 2.2, 4.0, 8.9 },
                       { 5.0, 5.3, 4.7, 5.1 },
                       { 5.0, 4.8, 5.2, 5.0 },
                       { 0, 0, 0, 0 },
                       { 0, 0, 0, 0 },
                       { 0, 0, 0, 0 },
                       { { "vx", { 0.4, -0.2, 0.1, -0.3 } },
                         { "vy", { -0.1, 0.3, -0.2, 0.0 } },
                         { "vz", { 0.2, -0.1, 0.0, -0.1 } } });
    // Pure slip-springs (bondType == 9), including a duplicate 1--2 and a
    // PBC-wrapping 1--4
    uSlipOnly.addBonds(4, { 1, 1, 1, 3 }, { 2, 2, 4, 4 }, { 9, 9, 9, 9 });

    pcd::DPDSimulator simCpu(
      uSlipOnly, 2, 9, false, "metal_zero_cov_slip_seed");
    pcd::DPDSimulator simMetal(
      uSlipOnly, 2, 9, false, "metal_zero_cov_slip_seed");
    simMetal.configBackend(pcd::DPDBackend::METAL);
    REQUIRE(simCpu.getNumBonds() == 0);
    REQUIRE(simCpu.getNumSlipSprings() == 4);

    for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
      sim->configA(25.0);
      sim->configSpringConstant(2.0);
      sim->configSigma(0.0);
      sim->configGamma(4.5);
    }

    compareDeterministicForcesAndStress(simCpu, simMetal, 1e-4, 1e-5);

    const pe::Box shearedTarget =
      uSlipOnly.getBox().withSimpleShear(0.4, pe::ShearPlane::XY);
    simCpu.configBoxDeformation(shearedTarget);
    simMetal.configBoxDeformation(shearedTarget);

    simCpu.runSimulation(10, false);
    simMetal.runSimulation(10, false);

    CHECK_NOTHROW(simMetal.validateState());
    checkVectorMatchesFp32(
      simMetal.getCoordinates(), simCpu.getCoordinates(), 1e-3, 1e-4);
    checkVectorMatchesFp32(
      simMetal.getVelocities(), simCpu.getVelocities(), 1e-3, 1e-4);
    checkMatrix3MatchesFp32(
      simMetal.getStressTensor(), simCpu.getStressTensor(), 1e-3, 1e-4);
    checkVectorMatchesFp32(
      simMetal.getBondLengths(), simCpu.getBondLengths(), 1e-3, 1e-4);
  }

  SECTION("Slip-spring MC with box deformation preserves slip-spring offsets")
  {
    const pe::Universe universe = loadMelt83Universe();
    pcd::DPDSimulator baseSim(
      universe, 2, 9, false, "metal_mc_deform_offsets_seed");
    baseSim.configA(25.0);
    baseSim.configSigma(0.0);
    baseSim.configGamma(0.0);
    baseSim.configSpringConstant(2.0);
    baseSim.configSlipspringLowCutoff(0.5);
    baseSim.configSlipspringHighCutoff(2.0);
    baseSim.configNumStepsDPD(5);
    baseSim.configNumStepsMC(15);

    const int created = baseSim.createSlipSprings(100, 2);
    REQUIRE(created > 0);

    const pe::Box shearedTarget =
      universe.getBox().withSimpleShear(0.5, pe::ShearPlane::XY);
    baseSim.configBoxDeformation(shearedTarget);

    pcd::DPDSimulator simCpu(baseSim);
    simCpu.configBackend(pcd::DPDBackend::CPU);
    pcd::DPDSimulator simMetal(baseSim);
    simMetal.configBackend(pcd::DPDBackend::METAL);

    REQUIRE_NOTHROW(simCpu.runSimulation(20, true));
    REQUIRE_NOTHROW(simMetal.runSimulation(20, true));

    CAPTURE(simCpu.getNumShifts(), simMetal.getNumShifts());
    CHECK(simMetal.getNumShifts() > 0);
    // fp32 rounding flips individual Metropolis decisions, after which the
    // RNG streams diverge: compare the acceptance statistics, not the paths
    // (the MC samples at the target k_B T = 1, accepting ~30% of the moves)
    CHECK(std::abs(simMetal.getNumShifts() - simCpu.getNumShifts()) <=
          0.25 * simCpu.getNumShifts());
    CHECK_NOTHROW(simMetal.validateState());
    CHECK(simMetal.getUniverse(true).getBox() == shearedTarget);

    pcd::DPDSimulator simCpuCheck(simMetal);
    simCpuCheck.configBackend(pcd::DPDBackend::CPU);
    compareDeterministicForcesAndStress(simCpuCheck, simMetal, 1e-3, 5e-4);
  }

  SECTION("Bond formation during Metal simulation")
  {
    const pe::Universe universe = loadUniverseFixture(
      "/structure/melt_213_a_47_106_xlinks_v_1.structure.out",
      { pu::AtomStyle::ANGLE });
    pcd::DPDSimulator sim(universe, 2, 9, false, "metal_bond_form_seed");
    sim.configBackend(pcd::DPDBackend::METAL);
    sim.configA(25.0);
    sim.configSigma(3.0);

    std::unordered_map<int, int> numBondsPerType;
    numBondsPerType[1] = 2;
    numBondsPerType[2] = 4;
    REQUIRE_NOTHROW(sim.configBondFormation(250, numBondsPerType, 2.2, 5));
    const size_t numBondsBefore = sim.getNumBonds();

    REQUIRE_NOTHROW(sim.runSimulation(80, false));
    REQUIRE_NOTHROW(sim.validateState());
#ifdef NDEBUG
    REQUIRE_NOTHROW(sim.validateNeighbourlist(1.0));
#endif
    CHECK(sim.getNumBonds() > numBondsBefore);

    const pe::Universe universeAfter = sim.getUniverse(false);
    const std::map<int, int> finalFunc =
      pylimer_tools::calc::determineFunctionalityPerType(universeAfter);
    CHECK(finalFunc.at(1) == 2);
    CHECK(finalFunc.at(2) <= 4);
  }

  SECTION("Incremental box deformation and immediate box deformation")
  {
    const pe::Universe universe = loadMelt83Universe();
    pcd::DPDSimulator sim(universe, 2, 9, false, "metal_deform_seed");
    sim.configBackend(pcd::DPDBackend::METAL);
    sim.configA(25.0);
    sim.configSigma(3.0);
    sim.configSpringConstant(2.0);

    const pe::Box baseBox = universe.getBox();
    const pe::Box immediateBox(1.1 * baseBox.getLowX(),
                               1.1 * baseBox.getHighX(),
                               baseBox.getLowY(),
                               baseBox.getHighY(),
                               (1.0 / 1.1) * baseBox.getLowZ(),
                               (1.0 / 1.1) * baseBox.getHighZ());
    REQUIRE_NOTHROW(sim.deformBoxImmediately(immediateBox));
    CHECK(sim.getVolume() == Catch::Approx(immediateBox.getVolume()));
    REQUIRE_NOTHROW(sim.runSimulation(20, false));
    CHECK_NOTHROW(sim.validateState());
#ifdef NDEBUG
    CHECK_NOTHROW(sim.validateNeighbourlist(1.0));
#endif

    const pe::Box shearedTarget =
      immediateBox.withSimpleShear(0.5, pe::ShearPlane::XY);
    sim.configBoxDeformation(shearedTarget);
    REQUIRE_NOTHROW(sim.runSimulation(20, false));
    CHECK_NOTHROW(sim.validateState());
#ifdef NDEBUG
    CHECK_NOTHROW(sim.validateNeighbourlist(1.0));
#endif
    CHECK(sim.getVolume() == Catch::Approx(shearedTarget.getVolume()));
    CHECK(sim.getUniverse(false).getBox() == shearedTarget);
  }

  SECTION("Step, average, autocorrelator, and MSD outputs")
  {
    const pe::Universe universe = loadMelt83Universe();
    pcd::DPDSimulator sim(universe, 2, 9, false, "metal_outputs_seed");
    sim.configBackend(pcd::DPDBackend::METAL);
    sim.configA(25.0);
    sim.configSigma(3.0);
    sim.configSpringConstant(2.0);

    const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
    const std::string stepFile =
      (tmpDir / "pylimer_metal_test_step.txt").string();
    const std::string avgFile =
      (tmpDir / "pylimer_metal_test_avg.txt").string();
    const std::string autocorrFile =
      (tmpDir / "pylimer_metal_test_autocorr.txt").string();
    const TempFileGuard cleanup({ stepFile, avgFile, autocorrFile });

    ps::OutputConfiguration stepCfg;
    stepCfg.filename = stepFile;
    stepCfg.outputEvery = 5;
    stepCfg.intValues = { ps::ComputedIntValues::STEP,
                          ps::ComputedIntValues::NUM_ATOMS };
    stepCfg.doubleValues = { ps::ComputedDoubleValues::TEMPERATURE,
                             ps::ComputedDoubleValues::PRESSURE,
                             ps::ComputedDoubleValues::STRESS_XX,
                             ps::ComputedDoubleValues::MSD };
    REQUIRE_NOTHROW(sim.configStepOutput({ stepCfg }));

    ps::OutputConfiguration avgCfg;
    avgCfg.filename = avgFile;
    avgCfg.useEvery = 5;
    avgCfg.outputEvery = 15;
    avgCfg.doubleValues = { ps::ComputedDoubleValues::TEMPERATURE,
                            ps::ComputedDoubleValues::PRESSURE,
                            ps::ComputedDoubleValues::MSD };
    REQUIRE_NOTHROW(sim.configAverageOutput({ avgCfg }));

    ps::OutputConfiguration acCfg;
    acCfg.filename = autocorrFile;
    acCfg.useEvery = 5;
    acCfg.outputEvery = 15;
    acCfg.doubleValues = { ps::ComputedDoubleValues::STRESS_XX,
                           ps::ComputedDoubleValues::STRESS_XY };
    REQUIRE_NOTHROW(sim.configAutoCorrelatorOutput({ acCfg }, 5, 10, 2));

    REQUIRE_NOTHROW(sim.startMeasuringMSDForAtoms({ 1, 4, 6 }));
    REQUIRE_NOTHROW(sim.runSimulation(30, false));

    CHECK(std::filesystem::exists(stepFile));
    CHECK(std::filesystem::file_size(stepFile) > 0);
    CHECK(std::filesystem::exists(avgFile));
    CHECK(std::filesystem::file_size(avgFile) > 0);
    CHECK(std::filesystem::exists(autocorrFile));
    CHECK(std::filesystem::file_size(autocorrFile) > 0);
  }

  SECTION(
    "Copy construction and Cereal restart round-trip preserve Metal state")
  {
    const pe::Universe universe = loadMelt83Universe();
    pcd::DPDSimulator sim(universe, 2, 9, false, "metal_copy_restart_seed");
    sim.configBackend(pcd::DPDBackend::METAL);
    sim.configA(25.0);
    sim.configSigma(3.0);
    sim.configSpringConstant(2.0);
    sim.runSimulation(20, false);

    // Copy construction
    pcd::DPDSimulator simCopy(sim);
    CHECK(simCopy.getBackend() == pcd::DPDBackend::METAL);
    CHECK(simCopy.getEffectiveBackend() == pcd::DPDBackend::METAL);
    CHECK(simCopy.getCoordinates().isApprox(sim.getCoordinates(), 1e-12));
    CHECK(simCopy.getVelocities().isApprox(sim.getVelocities(), 1e-12));
    CHECK(simCopy.getStressTensor().isApprox(sim.getStressTensor(), 1e-12));

#ifdef CEREALIZABLE
    const std::string restartFile = (std::filesystem::temp_directory_path() /
                                     "pylimer_metal_test_restart.bin")
                                      .string();
    const TempFileGuard cleanup({ restartFile });
    sim.writeRestartFile(restartFile);
    REQUIRE(std::filesystem::exists(restartFile));

    pcd::DPDSimulator simLoaded =
      pcd::DPDSimulator::readRestartFile(restartFile);
    CHECK(simLoaded.getBackend() == pcd::DPDBackend::METAL);
    CHECK(simLoaded.getEffectiveBackend() == pcd::DPDBackend::METAL);
    CHECK(simLoaded.getCoordinates().isApprox(sim.getCoordinates(), 1e-12));
    CHECK(simLoaded.getVelocities().isApprox(sim.getVelocities(), 1e-12));
    CHECK(simLoaded.getStressTensor().isApprox(sim.getStressTensor(), 1e-12));
    CHECK(simLoaded.getTemperature() == Catch::Approx(sim.getTemperature()));
    CHECK_NOTHROW(simLoaded.validateState());
#endif

    // Continue running on original, copy, and loaded restart -> same Philox
    // RNG stream (allowing FP32 atomic cell-list summation order drift)
    sim.runSimulation(10, false);
    simCopy.runSimulation(10, false);
    CHECK(
      (simCopy.getCoordinates() - sim.getCoordinates()).cwiseAbs().maxCoeff() <
      5e-4);
    CHECK(
      (simCopy.getVelocities() - sim.getVelocities()).cwiseAbs().maxCoeff() <
      2e-3);
    CHECK((simCopy.getStressTensor() - sim.getStressTensor())
            .cwiseAbs()
            .maxCoeff() < 5e-4);

#ifdef CEREALIZABLE
    simLoaded.runSimulation(10, false);
    CHECK((simLoaded.getCoordinates() - sim.getCoordinates())
            .cwiseAbs()
            .maxCoeff() < 5e-4);
    CHECK(
      (simLoaded.getVelocities() - sim.getVelocities()).cwiseAbs().maxCoeff() <
      2e-3);
    CHECK((simLoaded.getStressTensor() - sim.getStressTensor())
            .cwiseAbs()
            .maxCoeff() < 5e-4);
#endif
  }
}

TEST_CASE("DPD Metal handles edge cases and deterministic seed replay",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  SECTION("N = 0 empty universe")
  {
    const pe::Universe emptyU(10.0, 10.0, 10.0);
    pcd::DPDSimulator sim(emptyU, 2, 9, false, "metal_n0_seed");
    sim.configBackend(pcd::DPDBackend::METAL);
    CHECK(sim.getEffectiveBackend() == pcd::DPDBackend::METAL);

    Eigen::VectorXd forces(0);
    Eigen::Matrix3d stress = Eigen::Matrix3d::Ones();
    pcd::DPDPerformanceTimer timer;
    const double pressure = sim.computeForces(
      forces, stress, sim.getCoordinates(), sim.getVelocities(), timer);
    CHECK(pressure == 0.0);
    CHECK(stress.isZero());
    REQUIRE_NOTHROW(sim.runSimulation(10, false));
    CHECK_NOTHROW(sim.validateState());
  }

  SECTION("N = 1 single particle")
  {
    pe::Universe singleU(10.0, 10.0, 10.0);
    singleU.addAtoms(
      { 1 },
      { 2 },
      { 2.0 },
      { 3.0 },
      { 4.0 },
      { 0 },
      { 0 },
      { 0 },
      { { "vx", { 0.5 } }, { "vy", { -0.25 } }, { "vz", { 0.75 } } });
    pcd::DPDSimulator simCpu(singleU, 2, 9, false, "metal_n1_seed");
    pcd::DPDSimulator simMetal(singleU, 2, 9, false, "metal_n1_seed");
    simMetal.configBackend(pcd::DPDBackend::METAL);

    for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
      sim->configA(25.0);
      sim->configSigma(3.0);
      sim->configSpringConstant(2.0);
    }

    Eigen::VectorXd forces = Eigen::VectorXd::Ones(3);
    Eigen::Matrix3d stress = Eigen::Matrix3d::Ones();
    pcd::DPDPerformanceTimer timer;
    const double pressure = simMetal.computeForces(forces,
                                                   stress,
                                                   simMetal.getCoordinates(),
                                                   simMetal.getVelocities(),
                                                   timer);
    CHECK(pressure == 0.0);
    CHECK(forces.isZero());
    CHECK(stress.isZero());

    simCpu.runSimulation(10, false);
    simMetal.runSimulation(10, false);
    checkVectorMatchesFp32(
      simMetal.getCoordinates(), simCpu.getCoordinates(), 1e-4, 1e-5);
    checkVectorMatchesFp32(
      simMetal.getVelocities(), simCpu.getVelocities(), 1e-4, 1e-5);
    CHECK_NOTHROW(simMetal.validateState());
  }

  SECTION("N = 4 in tiny 2x2x2 box (nx < 3 fullAxisMask) and numBonds = 0")
  {
    pe::Universe tinyU(2.0, 2.0, 2.0);
    tinyU.addAtoms({ 1, 2, 3, 4 },
                   { 2, 2, 2, 2 },
                   { 0.2, 0.9, 1.4, 1.8 },
                   { 0.3, 0.7, 1.2, 1.7 },
                   { 0.4, 0.8, 1.3, 1.6 },
                   { 0, 0, 0, 0 },
                   { 0, 0, 0, 0 },
                   { 0, 0, 0, 0 },
                   { { "vx", { 0.4, -0.4, 0.2, -0.2 } },
                     { "vy", { -0.3, 0.3, 0.1, -0.1 } },
                     { "vz", { 0.2, -0.2, -0.5, 0.5 } } });

    pcd::DPDSimulator simCpu(tinyU, 2, 9, false, "metal_tiny_seed");
    pcd::DPDSimulator simMetal(tinyU, 2, 9, false, "metal_tiny_seed");
    simMetal.configBackend(pcd::DPDBackend::METAL);
    REQUIRE(simMetal.getNumBonds() == 0);

    for (pcd::DPDSimulator* sim : { &simCpu, &simMetal }) {
      sim->configA(25.0);
      sim->configSpringConstant(0.0);
      sim->configSigma(0.0);
      sim->configGamma(4.5);
    }
    compareDeterministicForcesAndStress(simCpu, simMetal, 1e-3, 1e-4);

    // Stochastic dynamics in tiny box with numBonds == 0
    simMetal.configSigma(3.0);
    REQUIRE_NOTHROW(simMetal.runSimulation(30, false));
    CHECK_NOTHROW(simMetal.validateState());
    CHECK_NOTHROW(simMetal.validateNeighbourlist(1.0));
    const Eigen::Vector3d netMom = sumVelocities(simMetal.getVelocities());
    CHECK(netMom.norm() < 1e-3);
  }

  SECTION("Deterministic replay with identical seed")
  {
    const pe::Universe universe = loadMelt83Universe();
    pcd::DPDSimulator sim1(universe, 2, 9, false, "metal_replay_seed");
    pcd::DPDSimulator sim2(universe, 2, 9, false, "metal_replay_seed");
    pcd::DPDSimulator simDiff(universe, 2, 9, false, "metal_other_seed");

    for (pcd::DPDSimulator* sim : { &sim1, &sim2, &simDiff }) {
      sim->configBackend(pcd::DPDBackend::METAL);
      sim->configA(25.0);
      sim->configSigma(3.0);
      sim->configSpringConstant(2.0);
      // Recompute initial forces on Metal so all instances share identical
      // starting forces (CPU constructor uses dynamic OpenMP scheduling).
      sim->refreshCurrentState();
      sim->runSimulation(10, false);
    }

    // Same Philox seed & stepCounter match within FP32 atomic cell-list
    // summation order drift, while a different seed diverges strongly.
    const double replayCoordMaxDiff =
      (sim1.getCoordinates() - sim2.getCoordinates()).cwiseAbs().maxCoeff();
    const double replayVelMaxDiff =
      (sim1.getVelocities() - sim2.getVelocities()).cwiseAbs().maxCoeff();
    const double replayStressMaxDiff =
      (sim1.getStressTensor() - sim2.getStressTensor()).cwiseAbs().maxCoeff();
    const double diffSeedCoordMaxDiff =
      (sim1.getCoordinates() - simDiff.getCoordinates()).cwiseAbs().maxCoeff();
    CAPTURE(replayCoordMaxDiff,
            replayVelMaxDiff,
            replayStressMaxDiff,
            diffSeedCoordMaxDiff);
    CHECK(replayCoordMaxDiff < 5e-4);
    CHECK(replayVelMaxDiff < 2e-3);
    CHECK(replayStressMaxDiff < 5e-4);
    CHECK(diffSeedCoordMaxDiff > 0.1);
  }
}

TEST_CASE("DPD Metal Backend Interleaved Benchmark",
          "[DPDSimulator][Metal][benchmark][long]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  // 1-shot cold-start measurement (Metal shader compilation + first upload +
  // 1-step execution)
  {
    const pe::Universe coldUniverse = loadMelt83Universe();
    pcd::DPDSimulator simCold(
      coldUniverse, 2, 9, false, "metal_bench_cold_seed", false);
    simCold.configBackend(pcd::DPDBackend::METAL);
    simCold.configA(25.0);
    simCold.configSigma(3.0);
    simCold.configGamma(4.5);
    simCold.configSpringConstant(2.0);
    simCold.configTimeStep(0.06);
    simCold.resetMetalProfileTimings();

    const std::chrono::steady_clock::time_point t0 =
      std::chrono::steady_clock::now();
    simCold.runSimulation(1, false);
    const std::chrono::steady_clock::time_point t1 =
      std::chrono::steady_clock::now();
    const double coldMs =
      std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::cout << "\n[Metal Cold Start] N=" << coldUniverse.getNrOfAtoms()
              << " wall=" << std::fixed << std::setprecision(3) << coldMs
              << " ms, gpuKernel=" << simCold.getMetalGpuKernelMs()
              << " ms, hostSync=" << simCold.getMetalHostSyncMs() << " ms\n"
              << std::endl;
  }

  struct BenchConfig
  {
    std::string label;
    size_t numAtoms;
    long int nSteps;
    bool useMelt83;
    bool withMC;
  };

  const std::vector<BenchConfig> configs = {
    { "N=1,000 (synth)", 1000, 200, false, false },
    { "N=8,300 (melt_83)", 8300, 200, true, false },
    { "N=8,300 (melt_83+500SS MC)", 8300, 100, true, true },
    { "N=50,000 (synth)", 50000, 100, false, false },
    { "N=100,000 (synth)", 100000, 100, false, false },
    { "N=100,000 (synth+5000SS MC)", 100000, 50, false, true },
    { "N=250,000 (synth)", 250000, 50, false, false },
  };

  struct BenchRow
  {
    std::string label;
    size_t numAtoms;
    long int nSteps;
    double cpuMedianMsPerStep;
    double cpuMeanMsPerStep;
    double metalMedianMsPerStep;
    double metalMeanMsPerStep;
    double gpuKernelMedianMsPerStep;
    double hostSyncMedianMsPerStep;
    double speedup;
    double finalMetalTemp;
  };

  std::vector<BenchRow> results;
  results.reserve(configs.size());

  constexpr int numReps = 3;
  constexpr long int warmupSteps = 10;

  for (const BenchConfig& cfg : configs) {
    const pe::Universe u =
      cfg.useMelt83 ? loadMelt83Universe()
                    : buildSyntheticMeltUniverse(cfg.numAtoms, 20261217ULL);
    REQUIRE(u.getNrOfAtoms() == cfg.numAtoms);

    pcd::DPDSimulator baseSim(u, 2, 9, false, "metal_bench_seed", false);
    baseSim.configA(25.0);
    baseSim.configSigma(3.0);
    baseSim.configGamma(4.5);
    baseSim.configSpringConstant(2.0);
    baseSim.configTimeStep(0.06);

    if (cfg.withMC) {
      baseSim.configSlipspringLowCutoff(0.5);
      baseSim.configSlipspringHighCutoff(2.0);
      baseSim.configNumStepsDPD(25);
      baseSim.configNumStepsMC(25);
      const int nToCreate = (cfg.numAtoms >= 50000) ? 5000 : 500;
      const int nCreated = baseSim.createSlipSprings(nToCreate, 2);
      REQUIRE(nCreated > 0);
    }

    pcd::DPDSimulator simCpu(baseSim);
    simCpu.configBackend(pcd::DPDBackend::CPU);
    pcd::DPDSimulator simMetal(baseSim);
    simMetal.configBackend(pcd::DPDBackend::METAL);

    // Warmup both backends before timed repetitions
    simCpu.runSimulation(warmupSteps, cfg.withMC);
    simMetal.runSimulation(warmupSteps, cfg.withMC);

    std::vector<double> cpuSamples;
    std::vector<double> metalSamples;
    std::vector<double> gpuKernelSamples;
    std::vector<double> hostSyncSamples;
    cpuSamples.reserve(numReps);
    metalSamples.reserve(numReps);
    gpuKernelSamples.reserve(numReps);
    hostSyncSamples.reserve(numReps);

    for (int rep = 0; rep < numReps; ++rep) {
      const std::chrono::steady_clock::time_point cpuStart =
        std::chrono::steady_clock::now();
      simCpu.runSimulation(cfg.nSteps, cfg.withMC);
      const std::chrono::steady_clock::time_point cpuEnd =
        std::chrono::steady_clock::now();
      const double cpuMsPerStep =
        std::chrono::duration<double, std::milli>(cpuEnd - cpuStart).count() /
        static_cast<double>(cfg.nSteps);
      cpuSamples.push_back(cpuMsPerStep);

      simMetal.resetMetalProfileTimings();
      const std::chrono::steady_clock::time_point metalStart =
        std::chrono::steady_clock::now();
      simMetal.runSimulation(cfg.nSteps, cfg.withMC);
      const std::chrono::steady_clock::time_point metalEnd =
        std::chrono::steady_clock::now();
      const double metalMsPerStep =
        std::chrono::duration<double, std::milli>(metalEnd - metalStart)
          .count() /
        static_cast<double>(cfg.nSteps);
      metalSamples.push_back(metalMsPerStep);
      gpuKernelSamples.push_back(simMetal.getMetalGpuKernelMs() /
                                 static_cast<double>(cfg.nSteps));
      hostSyncSamples.push_back(simMetal.getMetalHostSyncMs() /
                                static_cast<double>(cfg.nSteps));
    }

    const double tempCpu = simCpu.getTemperature();
    const double tempMetal = simMetal.getTemperature();
    CHECK(std::isfinite(tempCpu));
    CHECK(std::isfinite(tempMetal));
    CHECK(tempMetal > 0.5);
    CHECK(tempMetal < 2.0);

    const BenchmarkStats cpuStats = computeBenchmarkStats(cpuSamples);
    const BenchmarkStats metalStats = computeBenchmarkStats(metalSamples);
    const BenchmarkStats gpuStats = computeBenchmarkStats(gpuKernelSamples);
    const BenchmarkStats syncStats = computeBenchmarkStats(hostSyncSamples);

    results.push_back(BenchRow{
      cfg.label,
      cfg.numAtoms,
      cfg.nSteps,
      cpuStats.medianMsPerStep,
      cpuStats.meanMsPerStep,
      metalStats.medianMsPerStep,
      metalStats.meanMsPerStep,
      gpuStats.medianMsPerStep,
      syncStats.medianMsPerStep,
      cpuStats.medianMsPerStep / metalStats.medianMsPerStep,
      tempMetal,
    });
  }

  std::cout << "\n==================== DPD Metal vs CPU Interleaved Benchmark "
               "(Release + OpenMP) ====================\n";
  std::cout << std::left << std::setw(28) << "System" << std::right
            << std::setw(8) << "Steps" << std::setw(12) << "CPU med"
            << std::setw(12) << "CPU mean" << std::setw(12) << "Metal med"
            << std::setw(12) << "Metal mean" << std::setw(12) << "GPU kern"
            << std::setw(12) << "Host sync" << std::setw(10) << "Speedup"
            << std::setw(9) << "T_metal"
            << "\n";
  std::cout << std::left << std::setw(28) << "" << std::right << std::setw(8)
            << "" << std::setw(12) << "(ms/step)" << std::setw(12)
            << "(ms/step)" << std::setw(12) << "(ms/step)" << std::setw(12)
            << "(ms/step)" << std::setw(12) << "(ms/step)" << std::setw(12)
            << "(ms/step)" << std::setw(10) << "(CPU/GPU)" << std::setw(9) << ""
            << "\n";
  std::cout << std::string(127, '-') << "\n";

  std::cout << std::fixed;
  for (const BenchRow& row : results) {
    std::cout << std::left << std::setw(28) << row.label << std::right
              << std::setw(8) << row.nSteps << std::setprecision(4)
              << std::setw(12) << row.cpuMedianMsPerStep << std::setw(12)
              << row.cpuMeanMsPerStep << std::setw(12)
              << row.metalMedianMsPerStep << std::setw(12)
              << row.metalMeanMsPerStep << std::setw(12)
              << row.gpuKernelMedianMsPerStep << std::setw(12)
              << row.hostSyncMedianMsPerStep << std::setprecision(2)
              << std::setw(9) << row.speedup << "x" << std::setprecision(3)
              << std::setw(9) << row.finalMetalTemp << "\n";
  }
  std::cout << std::string(127, '=') << "\n" << std::endl;
}

TEST_CASE("DPD Metal leaves the current state on the CPU after an exception",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  const pe::Universe universe = loadMelt83Universe();
  pcd::DPDSimulator sim(universe, 2, 9, false, "metal_exception_seed");
  sim.configBackend(pcd::DPDBackend::METAL);
  sim.configA(20.0);
  pcd::DPDSimulator reference(sim);
  const Eigen::VectorXd initialCoordinates = sim.getCoordinates();

  CHECK_THROWS_AS(sim.runSimulation(
                    1000,
                    false,
                    []() -> bool { throw std::runtime_error("interrupted"); },
                    []() {}),
                  std::runtime_error);
  const long int numSteps = sim.getCurrentTimestep();
  REQUIRE(numSteps > 0);
  REQUIRE(numSteps < 1000);
  CHECK((sim.getCoordinates() - initialCoordinates).cwiseAbs().maxCoeff() >
        0.1);
  reference.runSimulation(numSteps, false);
  // the trajectories only agree while rounding differences are small
  CHECK(sim.getTemperature() ==
        Catch::Approx(reference.getTemperature()).epsilon(0.05));
  CHECK_NOTHROW(sim.validateState());
  CHECK_NOTHROW(sim.runSimulation(5, false));
  CHECK_NOTHROW(sim.validateNeighbourlist(1.0));
}

TEST_CASE("DPD Metal exchanges the forces of moved slip-springs",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  pcd::DPDSimulator simCpu(
    loadMelt83Universe(), 2, 9, false, "metal_mc_forces");
  // bonds only, for which the backends agree closely, and (with negligible
  // friction) a thermal energy of zero
  simCpu.configA(0.0);
  simCpu.configSigma(0.0);
  simCpu.configGamma(1e-9);
  simCpu.configVerletSkin(0.0);
  simCpu.configNumStepsDPD(2);
  simCpu.configNumStepsMC(5);
  REQUIRE(simCpu.createSlipSprings(300) == 300);
  // copies start from the same random number generator
  simCpu.refreshCurrentState();
  pcd::DPDSimulator simMetal(simCpu);
  simMetal.configBackend(pcd::DPDBackend::METAL);
  // one MC phase before the first, and one after the second step
  simCpu.runSimulation(3, true);
  simMetal.runSimulation(3, true);
  REQUIRE(simCpu.getNumShifts() > 0);
  checkVectorMatchesFp32(
    simMetal.getBondLengths(), simCpu.getBondLengths(), 1e-3, 1e-4);
  checkVectorMatchesFp32(
    simMetal.getVelocities(), simCpu.getVelocities(), 1e-3, 1e-3);
}

TEST_CASE("DPD Metal bonds stay accurate after diffusing over many boxes",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  const int images = GENERATE(0, 1000, 200000);
  const bool triclinic = GENERATE(false, true);
  CAPTURE(images, triclinic);
  const pe::Box box =
    triclinic ? pe::Box(0.0, 10.3, 0.0, 9.7, 0.0, 11.1, 1.3, -0.7, 0.9)
              : pe::Box(0.0, 10.3, 0.0, 9.7, 0.0, 11.1);
  pe::Universe u(box);
  // the second dimer is a neighbour of the first one, but many images away
  u.addAtoms({ 1, 2, 3, 4 },
             { 1, 1, 1, 1 },
             { 3.1, 4.2, 3.3, 4.6 },
             { 5.0, 5.3, 6.1, 6.4 },
             { 5.0, 4.8, 5.2, 5.0 },
             { 0, 0, images, images },
             { 0, 0, -images, -images },
             { 0, 0, images / 2, images / 2 });
  u.addBonds({ 1, 3 }, { 2, 4 });
  u.addBonds(1, { 1 }, { 3 }, { 9 });
  pcd::DPDSimulator simCpu(u, 2, 9, false, "metal_far_images");
  simCpu.configSigma(0.0);
  pcd::DPDSimulator simMetal(simCpu);
  simMetal.configBackend(pcd::DPDBackend::METAL);
  compareDeterministicForcesAndStress(simCpu, simMetal, 1e-5, 1e-5);
}

#ifdef USE_METAL
TEST_CASE("DPD Metal cell grid scales with the number of atoms",
          "[DPDSimulator][Metal]")
{
  CHECK(pcd::metalGridCellCap(0) == 2000000);
  CHECK(pcd::metalGridCellCap(1000) == 2000000);
  CHECK(pcd::metalGridCellCap(50000000) == 50000000);
  // 512^3 entries for the prefix sum, one of which is the end of the last cell
  CHECK(pcd::metalGridCellCap(1000000000) == 512L * 512L * 512L - 1L);
}
#endif

TEST_CASE("DPD Metal forces match the CPU on a grid of more than 2e6 cells",
          "[DPDSimulator][Metal][long]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  // cell-count: ~2.3e6 cells of the size of the cut-off
  const size_t numAtoms = 2500000;
  const bool triclinic = GENERATE(false, true);
  const pe::Box box = triclinic
                        ? pe::Box(0.0, 133., 0.0, 133., 0.0, 133., 20., 5., -9.)
                        : pe::Box(0.0, 133., 0.0, 133., 0.0, 133.);
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> fraction(0.0, 1.0);
  std::vector<pe::AtomId> ids(numAtoms);
  std::iota(ids.begin(), ids.end(), 1);
  std::vector<double> xs(numAtoms);
  std::vector<double> ys(numAtoms);
  std::vector<double> zs(numAtoms);
  for (size_t i = 0; i < numAtoms; ++i) {
    const Eigen::Vector3d pos =
      box.getCellMatrix() *
      Eigen::Vector3d(fraction(rng), fraction(rng), fraction(rng));
    xs[i] = pos[0];
    ys[i] = pos[1];
    zs[i] = pos[2];
  }
  const std::vector<int> zeros(numAtoms, 0);
  pe::Universe u(box);
  u.addAtoms(
    ids, std::vector<int>(numAtoms, 1), xs, ys, zs, zeros, zeros, zeros);
  pcd::DPDSimulator sim(u, 2, 9, false, "metal_large_grid");
  sim.configSigma(0.0);

  const Eigen::VectorXd coordinates = sim.getCoordinates();
  const Eigen::VectorXd velocities = Eigen::VectorXd::Zero(coordinates.size());
  Eigen::VectorXd forcesCpu = velocities;
  Eigen::VectorXd forcesMetal = velocities;
  Eigen::Matrix3d stress;
  pcd::DPDPerformanceTimer timer;
  sim.computeForces(forcesCpu, stress, coordinates, velocities, timer);
  sim.configBackend(pcd::DPDBackend::METAL);
  sim.computeForces(forcesMetal, stress, coordinates, velocities, timer);
  // the positions are only resolved to ~1e-5 in single precision
  CHECK((forcesCpu - forcesMetal).cwiseAbs().maxCoeff() < 2e-2);
}

TEST_CASE("DPD Metal backend refuses unsupported integrators and noise",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal is not available.");
  }
  pcd::DPDSimulator sim(loadMelt83Universe(), 2, 9, false, "unsupported");
  sim.configBackend(pcd::DPDBackend::METAL);
  CHECK_THROWS_AS(sim.configIntegrator(pcd::DPDIntegrator::DPD_VV),
                  std::invalid_argument);
  CHECK_THROWS_AS(
    sim.configRandomForceDistribution(pcd::RandomForceDistribution::GAUSSIAN),
    std::invalid_argument);
  sim.configBackend(pcd::DPDBackend::AUTO);
  REQUIRE(sim.getEffectiveBackend() == pcd::DPDBackend::METAL);
  sim.runSimulation(5, false);
  sim.configIntegrator(pcd::DPDIntegrator::DPD_VV);
  CHECK(sim.getEffectiveBackend() == pcd::DPDBackend::CPU);
  CHECK_NOTHROW(sim.runSimulation(5, false));
  CHECK_THROWS_AS(sim.configBackend(pcd::DPDBackend::METAL),
                  std::invalid_argument);
}

TEST_CASE("DPD Metal supports grand-canonical slip-springs",
          "[DPDSimulator][Metal]")
{
  if (!pcd::DPDSimulator::isMetalAvailable()) {
    SKIP("Metal is not available.");
  }
  pcd::DPDSimulator sim(loadMelt83Universe(), 2, 9, false, "metal_gc");
  sim.configBackend(pcd::DPDBackend::METAL);
  sim.configSlipSpringEnsemble(pcd::SlipSpringEnsemble::GRAND_CANONICAL);
  sim.configSlipSpringRedundancyHandling(
    pcd::SlipSpringRedundancyHandling::FULL_FORCE);
  sim.configSlipSpringFugacity(0.05);
  sim.configSlipspringHighCutoff(3.0);
  sim.configNumStepsDPD(2);
  sim.configNumStepsMC(2);
  sim.runSimulation(60, true);
  CHECK(sim.getNumSlipSprings() > 10);
  CHECK_NOTHROW(sim.validateState());

  // the forces of the changed slip-springs match the ones on the CPU
  sim.configSigma(0.0);
  pcd::DPDSimulator cpu(sim);
  cpu.configBackend(pcd::DPDBackend::CPU);
  compareDeterministicForcesAndStress(cpu, sim);

  // The GPU also handles that all slip-springs vanish. They are created at the
  // positions at which they are destroyed: if the beads moved in between, some
  // could not reach a chain end within the capture radius anymore. The chains
  // are short, since the time to diffuse to their ends increases with their
  // length
  pcd::DPDSimulator emptied(
    buildDenseGeneralBoxUniverse(pe::Box(4.0, 4.0, 4.0), "gc"),
    2,
    9,
    false,
    "metal_gc_empty");
  emptied.configBackend(pcd::DPDBackend::METAL);
  emptied.configSlipSpringFugacity(0.05);
  emptied.configSlipspringHighCutoff(3.0);
  emptied.configSlipSpringHopProbability(0.25);
  emptied.runSlipSpringKinetics(20, 5.0);
  CHECK(emptied.getNumSlipSprings() > 10);
  emptied.refreshCurrentState();
  emptied.configSlipSpringFugacity(0.0);
  emptied.runSlipSpringKinetics(20000, 5.0);
  CHECK(emptied.getNumSlipSprings() == 0);
  CHECK_NOTHROW(emptied.runSimulation(3, false));
}
