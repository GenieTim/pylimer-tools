#include "../../src/pylimer_tools_cpp/calc/UniverseStats.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/sim/DPDSimulator.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pe = pylimer_tools::entities;
namespace ps = pylimer_tools::sim;
namespace pu = pylimer_tools::utils;
namespace pcd = pylimer_tools::sim::dpd;

/**
 * @brief Auxiliary helper function: sets different output types
 *
 * @param simulator
 * @param averageFile
 * @param autocorrFile
 */
void
setupAllOutputs(pcd::DPDSimulator& simulator,
                const std::string& averageFile,
                const std::string& autocorrFile)
{
  std::vector<ps::ComputedDoubleValues> outputQuantities = {
    ps::ComputedDoubleValues::TEMPERATURE, ps::ComputedDoubleValues::PRESSURE,
    ps::ComputedDoubleValues::STRESS_XX,   ps::ComputedDoubleValues::STRESS_YY,
    ps::ComputedDoubleValues::STRESS_ZZ,   ps::ComputedDoubleValues::MSD
  };

  ps::OutputConfiguration config;
  config.filename = "";
  config.outputEvery = 1;
  config.doubleValues = outputQuantities;
  config.intValues = { ps::ComputedIntValues::STEP };

  std::vector<ps::OutputConfiguration> configs = { config };
  REQUIRE_NOTHROW(simulator.configStepOutput(configs));

  std::vector<ps::ComputedDoubleValues> averageQuantities = {
    ps::ComputedDoubleValues::TEMPERATURE, ps::ComputedDoubleValues::PRESSURE,
    ps::ComputedDoubleValues::STRESS_XX,   ps::ComputedDoubleValues::STRESS_YY,
    ps::ComputedDoubleValues::STRESS_ZZ,   ps::ComputedDoubleValues::MSD
  };

  ps::OutputConfiguration avgconfig;
  avgconfig.outputEvery = 20;
  avgconfig.filename = averageFile;
  avgconfig.doubleValues = averageQuantities;

  std::vector<ps::OutputConfiguration> avgconfigs = { avgconfig };
  REQUIRE_NOTHROW(simulator.configAverageOutput(avgconfigs));

  std::vector<ps::ComputedDoubleValues> autocorrelationQuantities = {
    ps::ComputedDoubleValues::STRESS_XX,  ps::ComputedDoubleValues::STRESS_YY,
    ps::ComputedDoubleValues::STRESS_ZZ,  ps::ComputedDoubleValues::STRESS_XY,
    ps::ComputedDoubleValues::STRESS_YZ,  ps::ComputedDoubleValues::STRESS_XZ,
    ps::ComputedDoubleValues::STRESS_NXY, ps::ComputedDoubleValues::STRESS_NYZ,
    ps::ComputedDoubleValues::STRESS_NXZ,
  };
  ps::OutputConfiguration autocorrconfig;
  autocorrconfig.outputEvery = 25;
  autocorrconfig.filename = autocorrFile;
  autocorrconfig.doubleValues = autocorrelationQuantities;

  std::vector<ps::OutputConfiguration> autocorrconfigs = { autocorrconfig };
  REQUIRE_NOTHROW(simulator.configAutoCorrelatorOutput(autocorrconfigs));

  std::vector<size_t> atomIdsForMSD = { 1, 4, 6 };
  REQUIRE_NOTHROW(simulator.startMeasuringMSDForAtoms(atomIdsForMSD));
}

TEST_CASE("DPD Simulator Works", "[analysis][DPDSimulator][long]")
{
  std::cout << "Running test \"DPD Simulator Works\"" << std::endl;
  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  std::string inputFile =
    suspectedPath + "/structure/melt_83_a_100.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  pe::UniverseSequence universeSequence = pe::UniverseSequence();
  std::vector<pu::AtomStyle> atomStyles = { pu::AtomStyle::HYBRID,
                                            pu::AtomStyle::BOND,
                                            pu::AtomStyle::EDPD };
  universeSequence.setDataFileAtomStyle(atomStyles);
  REQUIRE(universeSequence.getLength() == 0);
  universeSequence.initializeFromDataSequence({ { inputFile } });
  REQUIRE(universeSequence.getLength() == 1);
  pe::Universe universe = universeSequence.atIndex(0);

  pcd::DPDSimulator simulator =
    pcd::DPDSimulator(universe, 2, 9, false, "12th_seed");

  // configuration
  REQUIRE_NOTHROW(simulator.validateState());
  // CHECK_NOTHROW(simulator.validateNeighbourlist(2.0));
  // CHECK_NOTHROW(simulator.validateNeighbourlist(1.0));
  REQUIRE_NOTHROW(simulator.configA(25.));
  REQUIRE_NOTHROW(simulator.configSigma(3.));
  REQUIRE_NOTHROW(simulator.configSpringConstant(2.));
  REQUIRE_NOTHROW(simulator.configSlipspringLowCutoff(0.5));
  REQUIRE_NOTHROW(simulator.configSlipspringHighCutoff(2.0));

  // check that wrong configuration throws
  REQUIRE_THROWS(simulator.configSlipspringLowCutoff(3.0));
  REQUIRE_THROWS(simulator.configSlipspringLowCutoff(2.0));
  REQUIRE_THROWS(simulator.configSlipspringHighCutoff(0.5));

  // initial state – vgl. lammps. Again, caution, randomness!
  CHECK_THAT(simulator.getStressTensor().trace() / 3.,
             Catch::Matchers::WithinAbs(23.321285, 0.35));
  CHECK_THAT(simulator.getTemperature() + 1e-2,
             Catch::Matchers::WithinAbs(0. + 1e-2, 1e-15));
  Eigen::Matrix3d initialStressTensor = simulator.getStressTensor();
  CHECK_THAT(initialStressTensor(0, 0),
             Catch::Matchers::WithinAbs(23.456778, 0.75));
  CHECK_THAT(initialStressTensor(1, 1),
             Catch::Matchers::WithinAbs(23.374175, 0.75));
  CHECK_THAT(initialStressTensor(2, 2),
             Catch::Matchers::WithinAbs(23.401583, 0.75));
  CHECK_THAT(initialStressTensor(0, 1),
             Catch::Matchers::WithinAbs(-0.0085286852, 0.2));
  CHECK_THAT(initialStressTensor(0, 2),
             Catch::Matchers::WithinAbs(-0.10797027, 0.2));
  CHECK_THAT(initialStressTensor(1, 2),
             Catch::Matchers::WithinAbs(-0.035841973, 0.2));

  const std::filesystem::path tempDir = std::filesystem::temp_directory_path();
  std::string averageFile =
    (tempDir / "pylimer_dpd_test_melt_83_a_100.structure.avg-out.txt").string();
  std::string autocorrFile =
    (tempDir / "pylimer_dpd_test_melt_83_a_100.structure.autocorr-out.txt")
      .string();
  setupAllOutputs(simulator, averageFile, autocorrFile);

  // restart files
  // std::string restartFile = (tempDir / "dpd_restart_file.xml").string();
  std::string restartFile =
    (tempDir / "pylimer_dpd_test_restart_file.bin").string();
  simulator.configRestartOutput(restartFile, 30);

  // actual simulation – without slip-springs yet
  REQUIRE_NOTHROW(simulator.runSimulation(75, false));
  REQUIRE_NOTHROW(simulator.validateState());
  CHECK_THAT(simulator.getStressTensor().trace() / 3.,
             Catch::Matchers::WithinAbs(20.8, 1.));
  std::cout << "DPD ran, state validated." << std::endl;
  // CHECK_NOTHROW(simulator.validateNeighbourlist(2.0));
  // CHECK_NOTHROW(simulator.validateNeighbourlist(1.0));

  CHECK_THAT(simulator.getTemperature(), Catch::Matchers::WithinAbs(1.0, 0.5));
  CHECK_NOTHROW(simulator.validateState());

  simulator.createSlipSprings(100, 2);
  // turn down the DPD & MC steps as we don't do as many total steps
  REQUIRE_NOTHROW(simulator.configNumStepsDPD(25));
  REQUIRE_NOTHROW(simulator.configNumStepsMC(25));
  CHECK_NOTHROW(simulator.validateState());
  std::cout << "DPD slip-springs created." << std::endl;

  pe::Universe resultUniverse = simulator.getUniverse();
  CHECK(resultUniverse.getNrOfBonds() == 100 + universe.getNrOfBonds());
  CHECK(resultUniverse.getNrOfAtoms() == universe.getNrOfAtoms());
  CHECK_NOTHROW(simulator.validateState());

  CHECK_NOTHROW(simulator.configShiftOneAtATime(false));
  CHECK_NOTHROW(simulator.configShiftPossibilityEmpty(true));
  CHECK_NOTHROW(simulator.runSimulation(26, true));
  CHECK_NOTHROW(simulator.configShiftPossibilityEmpty(false));
  CHECK_NOTHROW(simulator.runSimulation(26, true));

  CHECK_NOTHROW(simulator.validateState());
  std::cout << "DPD ran with slip-springs (both), state validated."
            << std::endl;

  CHECK_NOTHROW(simulator.configShiftOneAtATime(true));
  CHECK_NOTHROW(simulator.configShiftPossibilityEmpty(true));
  CHECK_NOTHROW(simulator.runSimulation(26, true));
  CHECK_NOTHROW(simulator.configShiftPossibilityEmpty(false));
  CHECK_NOTHROW(simulator.runSimulation(26, true));

  CHECK_NOTHROW(simulator.validateState());
  std::cout << "DPD ran with slip-springs (single), state validated."
            << std::endl;
  CHECK_NOTHROW(simulator.validateNeighbourlist(1.0));

  CHECK(std::filesystem::exists(averageFile));
  std::remove(averageFile.c_str());
  CHECK(std::filesystem::exists(autocorrFile));
  std::remove(autocorrFile.c_str());

#ifdef CEREALIZABLE
  REQUIRE(std::filesystem::exists(restartFile));

  pcd::DPDSimulator sim2 = pcd::DPDSimulator::readRestartFile(restartFile);
  CHECK_NOTHROW(sim2.validateState());
  std::cout << "DPD read from restart file, state validated." << std::endl;
  REQUIRE_NOTHROW(sim2.runSimulation(5, false));
  CHECK(sim2.getTemperature() ==
        Catch::Approx(simulator.getTemperature()).margin(0.1));
  CHECK_NOTHROW(sim2.validateState());
  std::cout << "DPD ran from restart file, state validated." << std::endl;
  std::remove(restartFile.c_str());
#endif
};

#ifdef CEREALIZABLE
TEST_CASE("DPD Simulator Restart Files Work", "[analysis][DPDSimulator][long]")
{
  std::cout << "Running test \"DPD Simulator Restart Files Work\"" << std::endl;

  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  std::string inputFile =
    suspectedPath + "/structure/melt_83_a_100.structure.out";
  if (std::filesystem::exists(inputFile)) {
    pe::UniverseSequence universeSequence = pe::UniverseSequence();
    std::vector<pu::AtomStyle> atomStyles = { pu::AtomStyle::HYBRID,
                                              pu::AtomStyle::BOND,
                                              pu::AtomStyle::EDPD };
    universeSequence.setDataFileAtomStyle(atomStyles);
    REQUIRE(universeSequence.getLength() == 0);
    universeSequence.initializeFromDataSequence({ { inputFile } });
    REQUIRE(universeSequence.getLength() == 1);
    pe::Universe universe = universeSequence.atIndex(0);

    pcd::DPDSimulator simulator =
      pcd::DPDSimulator(universe, 2, 9, false, "1st_seed");

    const std::filesystem::path tempDir =
      std::filesystem::temp_directory_path();
    std::string averageFile =
      (tempDir / "pylimer_dpd_restart_melt_83_a_100.structure.avg-out.txt")
        .string();
    std::string autocorrFile =
      (tempDir / "pylimer_dpd_restart_melt_83_a_100.structure.autocorr-out.txt")
        .string();
    setupAllOutputs(simulator, averageFile, autocorrFile);

    simulator.createSlipSprings(100, 2);
    // turn down the DPD & MC steps as we don't do as many total steps
    REQUIRE_NOTHROW(simulator.configNumStepsDPD(25));
    REQUIRE_NOTHROW(simulator.configNumStepsMC(25));
    CHECK_NOTHROW(simulator.validateState());
    std::cout << "DPD slip-springs created." << std::endl;

    CHECK_NOTHROW(simulator.runSimulation(5, true));
    CHECK_NOTHROW(simulator.validateState());

    std::string restartFile =
      (tempDir / "pylimer_dpd_restart_test_file.bin").string();

    simulator.writeRestartFile(restartFile);

    CHECK_NOTHROW(simulator.validateState());

    pcd::DPDSimulator simulator2 =
      pcd::DPDSimulator::readRestartFile(restartFile);

    CHECK_NOTHROW(simulator2.validateState());
    CHECK_NOTHROW(simulator2.runSimulation(5, true));
    CHECK_NOTHROW(simulator2.validateState());
    std::cout << "DPD restart file is read appropriately." << std::endl;

    CHECK(std::filesystem::exists(averageFile));
    std::remove(averageFile.c_str());
    CHECK(std::filesystem::exists(autocorrFile));
    std::remove(autocorrFile.c_str());
    REQUIRE(std::filesystem::exists(restartFile));
    std::remove(restartFile.c_str());
  }
}
#endif

TEST_CASE("DPD Simulator Can Crosslink", "[analysis][DPDSimulator][long]")
{
  std::cout << "Running test \"DPD Simulator Can Crosslink\"" << std::endl;
  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  std::string inputFile =
    suspectedPath + "/structure/melt_213_a_47_106_xlinks_v_1.structure.out";
  if (std::filesystem::exists(inputFile)) {
    pe::UniverseSequence universeSequence = pe::UniverseSequence();
    REQUIRE(universeSequence.getLength() == 0);
    std::vector<pu::AtomStyle> atomStyles = { pu::AtomStyle::ANGLE };
    universeSequence.setDataFileAtomStyle(atomStyles);
    universeSequence.initializeFromDataSequence({ { inputFile } });
    REQUIRE(universeSequence.getLength() == 1);
    pe::Universe universe = universeSequence.atIndex(0);

    pcd::DPDSimulator simulator =
      pcd::DPDSimulator(universe, 2, 9, false, "seed2");

    // configuration
    REQUIRE_NOTHROW(simulator.validateState());
    REQUIRE_NOTHROW(simulator.configA(25.));
    REQUIRE_NOTHROW(simulator.configSigma(3.));
    // turn down the DPD & MC steps as we don't do as many total steps
    REQUIRE_NOTHROW(simulator.configNumStepsDPD(50));
    REQUIRE_NOTHROW(simulator.configNumStepsMC(50));
    REQUIRE_NOTHROW(simulator.configSlipspringLowCutoff(0.5));
    REQUIRE_NOTHROW(simulator.configSlipspringHighCutoff(2.0));
    REQUIRE_THROWS(simulator.configSlipspringLowCutoff(3.0));
    REQUIRE_THROWS(simulator.configSlipspringLowCutoff(2.0));
    REQUIRE_THROWS(simulator.configSlipspringHighCutoff(0.5));

    simulator.createSlipSprings(100, 2);
    // turn down the DPD & MC steps as we don't do as many total steps
    REQUIRE_NOTHROW(simulator.configNumStepsDPD(25));
    REQUIRE_NOTHROW(simulator.configNumStepsMC(25));

    std::vector<ps::ComputedDoubleValues> outputQuantities = {
      ps::ComputedDoubleValues::TEMPERATURE,
      ps::ComputedDoubleValues::PRESSURE,
      ps::ComputedDoubleValues::VOLUME,
      ps::ComputedDoubleValues::STRESS_XX,
      ps::ComputedDoubleValues::STRESS_YY,
      ps::ComputedDoubleValues::STRESS_ZZ,
      ps::ComputedDoubleValues::MSD
    };

    ps::OutputConfiguration config;
    config.filename = "";
    config.outputEvery = 5;
    config.doubleValues = outputQuantities;
    config.intValues = { ps::ComputedIntValues::STEP };

    std::vector<ps::OutputConfiguration> configs = { config };
    REQUIRE_NOTHROW(simulator.configStepOutput(configs));

    std::unordered_map<int, int> numBondsPerType;
    numBondsPerType[1] = 2;
    numBondsPerType[2] = 4;
    REQUIRE_NOTHROW(
      simulator.configBondFormation(250, numBondsPerType, 2.2, 5));
    size_t numBondsBefore = simulator.getNumBonds();

    // actual simulation
    REQUIRE_NOTHROW(simulator.runSimulation(250, false));
    REQUIRE_NOTHROW(simulator.validateState());
    std::cout << "DPD ran, state validated." << std::endl;

    // check that we actually have formed bonds
    CHECK(simulator.getNumBonds() >= (25 + numBondsBefore));
    pe::Universe universeAfter = simulator.getUniverse(false);
    std::map<int, int> finalFunctionalityPerType =
      pylimer_tools::calc::determineFunctionalityPerType(universeAfter);
    CHECK(finalFunctionalityPerType.at(1) == 2.);
    CHECK(finalFunctionalityPerType.at(2) <= 4.);
  }
};

TEST_CASE("DPD Simulator Computes Correct Forces",
          "[analysis][DPDSimulator][long]")
{
  std::cout << "Running test \"DPD Simulator Computes Correct Forces\""
            << std::endl;
  // note that the random force might lead to deviations compared to LAMMPS
  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  std::string inputFile =
    suspectedPath + "/structure/melt_83_a_100.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  pe::UniverseSequence universeSequence = pe::UniverseSequence();
  REQUIRE(universeSequence.getLength() == 0);
  std::vector<pu::AtomStyle> atomStyles = { pu::AtomStyle::HYBRID,
                                            pu::AtomStyle::BOND,
                                            pu::AtomStyle::EDPD };
  universeSequence.setDataFileAtomStyle(atomStyles);
  universeSequence.initializeFromDataSequence({ { inputFile } });
  REQUIRE(universeSequence.getLength() == 1);
  pe::Universe universe = universeSequence.atIndex(0);

  pcd::DPDSimulator simulator =
    pcd::DPDSimulator(universe, 2, 9, false, "14th_seed");

  // configuration
  REQUIRE_NOTHROW(simulator.validateState());
  CHECK(simulator.getVolume() == Catch::Approx(2766.6667));
  // CHECK_NOTHROW(simulator.validateNeighbourlist(2.0));
  // CHECK_NOTHROW(simulator.validateNeighbourlist(1.0));

  // DISABLE all forces by configuration
  REQUIRE_NOTHROW(simulator.configA(0.));
  REQUIRE_NOTHROW(simulator.configSigma(0.));
  REQUIRE_NOTHROW(simulator.configSpringConstant(0.));

  REQUIRE_NOTHROW(simulator.refreshCurrentState());
  CHECK(simulator.getStressTensor().trace() / 3. == Catch::Approx(0.));
  CHECK(simulator.getStressTensor()(1, 2) == Catch::Approx(0.));
  CHECK(simulator.getStressTensor()(1, 1) == Catch::Approx(0.));

  // gradually add forces
  REQUIRE_NOTHROW(simulator.configA(25.));
  REQUIRE_NOTHROW(simulator.refreshCurrentState());
  CHECK(simulator.getStressTensor().trace() / 3. == Catch::Approx(25.259583));
  CHECK(simulator.getStressTensor()(0, 0) == Catch::Approx(25.394731));
  CHECK(simulator.getStressTensor()(1, 1) == Catch::Approx(25.249986));
  CHECK(simulator.getStressTensor()(1, 2) == Catch::Approx(-0.033026848));

  REQUIRE_NOTHROW(simulator.configA(0.));
  REQUIRE_NOTHROW(simulator.configSpringConstant(2.));
  REQUIRE_NOTHROW(simulator.refreshCurrentState());
  CHECK(simulator.getStressTensor().trace() / 3. == Catch::Approx(-1.78695));
  CHECK(simulator.getStressTensor()(0, 0) == Catch::Approx(-1.8259387));
  CHECK(simulator.getStressTensor()(1, 1) == Catch::Approx(-1.7699664));
  CHECK(simulator.getStressTensor()(1, 2) == Catch::Approx(0.021150486));

  // CAUTION, randomness
  REQUIRE_NOTHROW(simulator.configSigma(3.));
  REQUIRE_NOTHROW(simulator.refreshCurrentState());
  CHECK_THAT(simulator.getStressTensor().trace() / 3.,
             Catch::Matchers::WithinAbs(-1.8487375, 0.5));

  // complete initial state
  REQUIRE_NOTHROW(simulator.configA(25.));
  REQUIRE_NOTHROW(simulator.configSigma(3.));
  REQUIRE_NOTHROW(simulator.configSpringConstant(2.));
  REQUIRE_NOTHROW(simulator.refreshCurrentState());
  CHECK_THAT(simulator.getStressTensor().trace() / 3.,
             Catch::Matchers::WithinAbs(23.321285, 0.5));
  CHECK(simulator.getTemperature() + 1e-2 == Catch::Approx(0. + 1e-2));
  Eigen::Matrix3d initialStressTensor = simulator.getStressTensor();
  CHECK_THAT(initialStressTensor(0, 0),
             Catch::Matchers::WithinAbs(23.456778, 0.75));
  CHECK_THAT(initialStressTensor(1, 1),
             Catch::Matchers::WithinAbs(23.374175, 0.75));
  CHECK_THAT(initialStressTensor(2, 2),
             Catch::Matchers::WithinAbs(23.401583, 0.75));
  CHECK_THAT(initialStressTensor(0, 1),
             Catch::Matchers::WithinAbs(-0.0085286852, 0.15));
  CHECK_THAT(initialStressTensor(0, 2),
             Catch::Matchers::WithinAbs(-0.10797027, 0.15));
  CHECK_THAT(initialStressTensor(1, 2),
             Catch::Matchers::WithinAbs(-0.035841973, 0.15));
  REQUIRE_NOTHROW(simulator.validateState());

  // short run because we can

  const std::filesystem::path tempDir = std::filesystem::temp_directory_path();
  std::string averageFile =
    (tempDir / "pylimer_dpd_short_melt_83_a_100.structure.avg-out.txt")
      .string();
  std::string autocorrFile =
    (tempDir / "pylimer_dpd_short_melt_83_a_100.structure.autocorr-out.txt")
      .string();
  setupAllOutputs(simulator, averageFile, autocorrFile);
  REQUIRE_NOTHROW(simulator.runSimulation(5, false));
  REQUIRE_NOTHROW(simulator.runSimulation(5, true));

  CHECK(std::filesystem::exists(averageFile));
  std::remove(averageFile.c_str());
  CHECK(std::filesystem::exists(autocorrFile));
  std::remove(autocorrFile.c_str());
}

TEST_CASE("DPD Simulator Converts Correctly", "[analysis][DPDSimulator]")
{
  std::cout << "Running test \"DPD Simulator Converts Correctly\"" << std::endl;
  // note that the random force might lead to deviations compared to LAMMPS
  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  std::string inputFile =
    suspectedPath + "/structure/melt_83_a_100.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  pe::UniverseSequence universeSequence = pe::UniverseSequence();
  REQUIRE(universeSequence.getLength() == 0);
  universeSequence.setDataFileAtomStyle(
    { pu::AtomStyle::HYBRID, pu::AtomStyle::BOND, pu::AtomStyle::EDPD });
  universeSequence.initializeFromDataSequence({ { inputFile } });
  REQUIRE(universeSequence.getLength() == 1);
  pe::Universe universe = universeSequence.atIndex(0);

  pcd::DPDSimulator simulator =
    pcd::DPDSimulator(universe, 2, 9, false, "12th_seed");

  pe::Universe resultUniverse = simulator.getUniverse();

  CHECK(resultUniverse.getNrOfAtoms() == universe.getNrOfAtoms());
  CHECK(resultUniverse.getNrOfBonds() == universe.getNrOfBonds());
  const pe::EdgeList previousEdges = universe.getEdges();
  const pe::EdgeList newEdges = resultUniverse.getEdges();

  for (size_t i = 0; i < resultUniverse.getNrOfBonds(); ++i) {
    CHECK(previousEdges.from[i] == newEdges.from[i]);
    CHECK(previousEdges.to[i] == newEdges.to[i]);
    CHECK(previousEdges.type[i] == newEdges.type[i]);
  }

  CHECK_NOTHROW(simulator.validateNeighbourlist(1.0));
  CHECK_NOTHROW(simulator.attemptBondFormation());
  CHECK_NOTHROW(simulator.relocateSlipSprings());
}

TEST_CASE("DPD can deform box", "[analysis][DPDSimulator][long]")
{
  std::cout << "Running test \"DPD can deform box\"" << std::endl;

  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  std::string inputFile =
    suspectedPath + "/structure/"
                    "crosslinked_p_0.98_melt_100_a_38_50_xlinks_v_22.structure."
                    "out-equilibration_do_crosslink.structure.out";
  if (std::filesystem::exists(inputFile)) {
    pe::UniverseSequence universeSequence = pe::UniverseSequence();
    REQUIRE(universeSequence.getLength() == 0);
    universeSequence.initializeFromDataSequence({ { inputFile } });
    REQUIRE(universeSequence.getLength() == 1);
    pe::Universe universe = universeSequence.atIndex(0);

    pcd::DPDSimulator simulator =
      pcd::DPDSimulator(universe, 2, 9, false, "25th_seed");

    std::vector<ps::ComputedDoubleValues> outputQuantities = {
      ps::ComputedDoubleValues::TEMPERATURE,
      ps::ComputedDoubleValues::PRESSURE,
      ps::ComputedDoubleValues::VOLUME,
      ps::ComputedDoubleValues::STRESS_XX,
      ps::ComputedDoubleValues::STRESS_YY,
      ps::ComputedDoubleValues::STRESS_ZZ,
      ps::ComputedDoubleValues::MSD
    };

    ps::OutputConfiguration config;
    config.filename = "";
    config.outputEvery = 5;
    config.doubleValues = outputQuantities;
    config.intValues = { ps::ComputedIntValues::STEP };

    std::vector<ps::OutputConfiguration> configs = { config };
    REQUIRE_NOTHROW(simulator.configStepOutput(configs));

    REQUIRE_NOTHROW(simulator.validateState());
    REQUIRE_NOTHROW(simulator.createSlipSprings(100, 2));
    REQUIRE_NOTHROW(simulator.validateState());
    REQUIRE_NOTHROW(simulator.runSimulation(10));
    REQUIRE_NOTHROW(simulator.validateState());

    pe::Box secondBox = pe::Box(1.1 * universe.getBox().getLowX(),
                                1.1 * universe.getBox().getHighX(),
                                universe.getBox().getLowY(),
                                universe.getBox().getHighY(),
                                (1. / 1.1) * universe.getBox().getLowZ(),
                                (1. / 1.1) * universe.getBox().getHighZ());

    CHECK(secondBox.getVolume() == Catch::Approx(simulator.getVolume()));

    const bool immediateDeform = GENERATE(false, true);
    CAPTURE(immediateDeform);

    if (immediateDeform) {
      simulator.deformBoxImmediately(secondBox);

      REQUIRE_NOTHROW(simulator.runSimulation(200));
      REQUIRE_NOTHROW(simulator.validateState());
    } else {
      simulator.configBoxDeformation(secondBox);

      REQUIRE_NOTHROW(simulator.runSimulation(200));
      REQUIRE_NOTHROW(simulator.validateState());

      REQUIRE_NOTHROW(simulator.runSimulation(50));
      REQUIRE_NOTHROW(simulator.validateState());
    }
  }
}

TEST_CASE("New PBC computation is correct", "[analysis][DPDSimulator][1proc]")
{
  std::cout << "Running test \"New PBC computation is correct\"" << std::endl;
  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  std::string inputFile =
    suspectedPath + "/structure/"
                    "crosslinked_p_0.98_melt_100_a_3_50_xlinks_v_14.converted."
                    "structure.out-equilibration_do_crosslink.structure.out";
  if (std::filesystem::exists(inputFile)) {
#ifdef OPENMP_FOUND
    // we cannot have more than 1 thread, otherwise the random number generator
    // will not play nicely.
    omp_set_num_threads(1);
#endif

    pe::UniverseSequence universeSequence = pe::UniverseSequence();
    REQUIRE(universeSequence.getLength() == 0);
    universeSequence.initializeFromDataSequence({ { inputFile } });
    REQUIRE(universeSequence.getLength() == 1);
    pe::Universe universe = universeSequence.atIndex(0);

    pcd::DPDSimulator simulator =
      pcd::DPDSimulator(universe, 2, 9, false, "15th_seed");

#ifdef OPENMP_FOUND
    simulator.setNumOmpThreads(1);
#endif
    REQUIRE(simulator.getNumOmpThreads() == 1);
    simulator.createSlipSprings(100, 2);

    // invoke copy-constructor
    pcd::DPDSimulator simulator2 = simulator;
#ifdef OPENMP_FOUND
    simulator2.setNumOmpThreads(1);
#endif
    REQUIRE(simulator.getNumOmpThreads() == 1);

    // switch to "common" PBC
    simulator2.configAssumeBoxLargeEnough();

    simulator.reseedRandomness("15th_seed");
    simulator.refreshCurrentState();
    simulator2.reseedRandomness("15th_seed");
    simulator2.refreshCurrentState();

    CHECK(simulator.getUniformRandBetween0And1() ==
          simulator2.getUniformRandBetween0And1());
    CHECK_THAT(simulator.getTemperature(),
               Catch::Matchers::WithinRel(simulator2.getTemperature()));
    CHECK(simulator.getBondLengths().isApprox(simulator2.getBondLengths()));
    CHECK(simulator.getStressTensor().isApprox(simulator2.getStressTensor()));
    // std::cout << simulator.getStressTensor() << std::endl;
  }
}

TEST_CASE("For large systems the PBC method does not matter",
          "[analysis][DPDSimulator][1proc][long]")
{
  /**
   * @brief Currently, this test fails.
   *
   * This might be ok,
   * demonstrating that the PBC method *does* matter.
   */
  std::cout
    << "Running test \"For large systems the PBC method does not matter\""
    << std::endl;
  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  std::string inputFile = suspectedPath +
                          "/structure/"
                          "3d-diamond-lattice_3x3x3_a_23_d_3_v_0.structure.out";

#ifdef OPENMP_FOUND
  // we cannot have more than 1 thread, otherwise the random number generator
  // will not play nicely.
  omp_set_dynamic(0);
  omp_set_num_threads(1);
#endif

  if (std::filesystem::exists(inputFile)) {
    pe::UniverseSequence universeSequence = pe::UniverseSequence();
    REQUIRE(universeSequence.getLength() == 0);
    universeSequence.initializeFromDataSequence({ { inputFile } });
    REQUIRE(universeSequence.getLength() == 1);
    pe::Universe universe = universeSequence.atIndex(0);

    pcd::DPDSimulator simulator =
      pcd::DPDSimulator(universe, 2, 9, false, "19th_seed");
#ifdef OPENMP_FOUND
    simulator.setNumOmpThreads(1);
#endif

    REQUIRE(simulator.getNumOmpThreads() == 1);
    simulator.createSlipSprings(static_cast<int>(0.1 * universe.getNrOfAtoms()),
                                2);

    std::vector<ps::ComputedDoubleValues> outputQuantities = {
      ps::ComputedDoubleValues::TEMPERATURE,
      ps::ComputedDoubleValues::PRESSURE,
      ps::ComputedDoubleValues::MAX_B,
      ps::ComputedDoubleValues::MEAN_B
    };

    ps::OutputConfiguration config;
    config.filename = "";
    config.outputEvery = 1;
    config.doubleValues = outputQuantities;
    config.intValues = { ps::ComputedIntValues::STEP };

    std::vector<ps::OutputConfiguration> configs = { config };
    REQUIRE_NOTHROW(simulator.configStepOutput(configs));

    // invoke copy-constructor
    pcd::DPDSimulator simulator2 = pcd::DPDSimulator(simulator);
#ifdef OPENMP_FOUND
    simulator.setNumOmpThreads(1);
    simulator2.setNumOmpThreads(1);
#endif

    REQUIRE(simulator.getNumOmpThreads() == 1);
    REQUIRE(simulator2.getNumOmpThreads() == 1);
    // switch to "common" PBC
    simulator2.configAssumeBoxLargeEnough();

    REQUIRE(!simulator.assumesBoxLargeEnough());
    REQUIRE(simulator2.assumesBoxLargeEnough());

    simulator.reseedRandomness("20th_seed");
    simulator.refreshCurrentState();
    simulator2.reseedRandomness("20th_seed");
    simulator2.refreshCurrentState();

    REQUIRE(simulator.getUniformRandBetween0And1() ==
            simulator2.getUniformRandBetween0And1());
    CHECK_THAT(simulator.getTemperature(),
               Catch::Matchers::WithinRel(simulator2.getTemperature()));
    REQUIRE(simulator.getBondLengths().isApprox(simulator2.getBondLengths()));
    REQUIRE(simulator.getStressTensor().isApprox(simulator2.getStressTensor()));
    REQUIRE(simulator.getUniformRandBetween0And1() ==
            simulator2.getUniformRandBetween0And1());

    // not sure what value is sensible here...
    simulator.runSimulation(50, true);
    simulator2.runSimulation(50, true);

    REQUIRE(simulator.getNumOmpThreads() == 1);
    REQUIRE(simulator2.getNumOmpThreads() == 1);

    CHECK(simulator.getUniformRandBetween0And1() ==
          simulator2.getUniformRandBetween0And1());
    CHECK_THAT(simulator.getTemperature(),
               Catch::Matchers::WithinRel(simulator2.getTemperature()));
    CHECK(simulator.getBondLengths().isApprox(simulator2.getBondLengths()));
    CHECK(simulator.getStressTensor().isApprox(simulator2.getStressTensor()));
  }
}

TEST_CASE("DPD Simulator's restart files are accurate",
          "[analysis][DPDSimulator][1proc][long]")
{
  // note that the random force might lead to deviations compared to LAMMPS
  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  std::string inputFile =
    suspectedPath + "/structure/melt_83_a_100.structure.out";
  if (std::filesystem::exists(inputFile)) {
    pe::UniverseSequence universeSequence = pe::UniverseSequence();
    REQUIRE(universeSequence.getLength() == 0);
    universeSequence.setDataFileAtomStyle(
      { pu::AtomStyle::HYBRID, pu::AtomStyle::BOND, pu::AtomStyle::EDPD });
    universeSequence.initializeFromDataSequence({ { inputFile } });
    REQUIRE(universeSequence.getLength() == 1);
    pe::Universe universe = universeSequence.atIndex(0);

    pcd::DPDSimulator simulator =
      pcd::DPDSimulator(universe, 2, 9, false, "14th_seed");

    simulator.createSlipSprings(100, 2);

    std::string restartFile = "restartFile-for-accuracy-test.bin";
#ifdef CEREALIZABLE
    simulator.writeRestartFile(restartFile);

    REQUIRE(std::filesystem::exists(restartFile));

    pcd::DPDSimulator sim2 = pcd::DPDSimulator::readRestartFile(restartFile);

    std::remove(restartFile.c_str());
#else
    pcd::DPDSimulator sim2 = simulator;
#endif

#ifdef OPENMP_FOUND
    // we cannot have more than 1 thread, otherwise the random number generator
    // will not play nicely.
    omp_set_num_threads(1);
    simulator.setNumOmpThreads(1);
    sim2.setNumOmpThreads(1);
#endif

    CHECK(simulator.getCoordinates().isApprox(sim2.getCoordinates()));
    CHECK(simulator.getBondLengths().isApprox(sim2.getBondLengths()));
    CHECK(simulator.getStressTensor().isApprox(sim2.getStressTensor()));
    CHECK(sim2.getTemperature() == simulator.getTemperature());
    CHECK_NOTHROW(sim2.validateState());

    for (size_t i = 0; i < 1000; ++i) {
      CHECK(sim2.getUniformRandBetween0And1() ==
            simulator.getUniformRandBetween0And1());
      CHECK(sim2.getUniformRandMean0Std1() ==
            simulator.getUniformRandMean0Std1());
    }

    simulator.refreshCurrentState();
    sim2.refreshCurrentState();

    CHECK(simulator.getCoordinates().isApprox(sim2.getCoordinates()));
    CHECK(simulator.getBondLengths().isApprox(sim2.getBondLengths()));
    CHECK(simulator.getStressTensor().isApprox(sim2.getStressTensor()));
    CHECK(sim2.getTemperature() == simulator.getTemperature());

    for (size_t i = 0; i < 10; ++i) {
      CHECK(sim2.getUniformRandBetween0And1() ==
            simulator.getUniformRandBetween0And1());
      CHECK(sim2.getUniformRandMean0Std1() ==
            simulator.getUniformRandMean0Std1());
    }

    simulator.runSimulation(500, false);
    sim2.runSimulation(500, false);

    CHECK(simulator.getCoordinates().isApprox(sim2.getCoordinates()));
    CHECK(simulator.getBondLengths().isApprox(sim2.getBondLengths()));
    CHECK(sim2.getTemperature() == simulator.getTemperature());
  }
}
#ifdef CEREALIZABLE
TEST_CASE("DPD Simulator can be serialized",
          "[DPDSimulator][serialization][1proc][long]")
{
  // note that the random force might lead to deviations compared to LAMMPS
  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  const std::string inputFile = GENERATE_COPY(values<std::string>(
    { // suspectedPath +
      // "/structure/melt_213_a_47_106_xlinks_v_1.structure.out",
      suspectedPath + "/structure/network_100_a_46.structure.out" }));
  {
    INFO("Using structure file " << inputFile);
    REQUIRE(std::filesystem::exists(inputFile));
    pe::UniverseSequence universeSequence = pe::UniverseSequence();
    REQUIRE(universeSequence.getLength() == 0);
    universeSequence.initializeFromDataSequence({ { inputFile } });
    REQUIRE(universeSequence.getLength() == 1);
    pe::Universe universe = universeSequence.atIndex(0);
    universe.resampleVelocities(0.0, 2.0, "abcSEED", false);
    CHECK(universe.vertexPropertyExists("vx"));
    CHECK(universe.vertexPropertyExists("vy"));
    CHECK(universe.vertexPropertyExists("vz"));

    pcd::DPDSimulator simulator =
      pcd::DPDSimulator(universe, 2, 9, false, "14th_seed");
    CHECK_FALSE(simulator.getVelocities().isZero());

    double T = simulator.getTemperature();
    CHECK(T > 0.0);

    CHECK_THROWS(simulator.configSlipspringHighCutoff(-1));
    CHECK_NOTHROW(simulator.configSlipspringHighCutoff(2.));
    CHECK_THROWS(simulator.configSlipspringLowCutoff(3.));
    CHECK_NOTHROW(simulator.configSlipspringLowCutoff(0.5));
    simulator.createSlipSprings(100, 2);

    simulator.configNumStepsMC(50);
    simulator.configNumStepsDPD(50);
    simulator.configShiftPossibilityEmpty(true);
    simulator.configAssumeBoxLargeEnough();
    CHECK(simulator.getCurrentTime(0.) == 0.);
    CHECK(simulator.getCurrentTime(1000.) == 0.);

    std::string restartFile = "restartFile-for-accuracy-test.bin";
    simulator.writeRestartFile(restartFile);

    REQUIRE(std::filesystem::exists(restartFile));

    pcd::DPDSimulator sim2 = pcd::DPDSimulator::readRestartFile(restartFile);
    std::remove(restartFile.c_str());

    // on 1 proc, expect equal randomness state
    CHECK(simulator.getUniformRandBetween0And1() ==
          sim2.getUniformRandBetween0And1());

    // and equal everything else
    CHECK(simulator.getCoordinates().isApprox(sim2.getCoordinates()));
    CHECK(simulator.getBondLengths().isApprox(sim2.getBondLengths()));
    CHECK(simulator.getStressTensor().isApprox(sim2.getStressTensor()));
    CHECK(sim2.getTemperature() == simulator.getTemperature());
    CHECK(simulator.computeBondLength(2) == sim2.computeBondLength(2));

    // when reseeding the randomness, the state should be different
    CHECK_NOTHROW(sim2.reseedRandomness(""));
    CHECK_NOTHROW(simulator.reseedRandomness(""));
    CHECK(simulator.getUniformRandBetween0And1() !=
          sim2.getUniformRandBetween0And1());

    // finally, some other methods should work as well on the clone,
    // without issues
    CHECK_NOTHROW(sim2.validateNeighbourlist(1.));
    std::unordered_map<int, int> numBondsPerType = {};
    numBondsPerType[0] = 2;
    numBondsPerType[1] = 2;
    numBondsPerType[2] = 4;
    numBondsPerType[3] = 2;
    sim2.configBondFormation(3, numBondsPerType);
    CHECK_NOTHROW(sim2.attemptBondFormation());
    CHECK_NOTHROW(sim2.relocateSlipSprings());
    pe::Box newBox = pe::Box(10, 12, 10);
    CHECK_NOTHROW(sim2.deformBoxImmediately(newBox));
  }
}
#endif

TEST_CASE("OutputSupportingSimulation handles multiple autocorrelation configs "
          "and useEvery > 1",
          "[analysis][DPDSimulator][Correlator]")
{
  pe::Universe u(5.0, 5.0, 5.0);
  u.addAtoms({ 1, 2, 3, 4 },
             { 1, 1, 1, 1 },
             { 0.5, 1.5, 2.5, 3.5 },
             { 1.0, 1.0, 1.0, 1.0 },
             { 1.0, 1.0, 1.0, 1.0 },
             { 0, 0, 0, 0 },
             { 0, 0, 0, 0 },
             { 0, 0, 0, 0 });
  u.addBonds({ 1, 2, 3 }, { 2, 3, 4 });

  pcd::DPDSimulator simulator(u, 2, 9, false, "autocorr_test");

  const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
  const std::string file1 = (tmpDir / "pylimer_test_autocorr_1.txt").string();
  const std::string file2 = (tmpDir / "pylimer_test_autocorr_2.txt").string();
  std::remove(file1.c_str());
  std::remove(file2.c_str());

  struct TempFileCleanup
  {
    std::string path1;
    std::string path2;
    ~TempFileCleanup()
    {
      std::remove(path1.c_str());
      std::remove(path2.c_str());
    }
  };
  const TempFileCleanup cleanup{ file1, file2 };

  ps::OutputConfiguration ac1;
  ac1.filename = file1;
  ac1.useEvery = 2;
  ac1.outputEvery = 4;
  ac1.doubleValues = { ps::ComputedDoubleValues::STRESS_XX };

  ps::OutputConfiguration ac2;
  ac2.filename = file2;
  ac2.useEvery = 2;
  ac2.outputEvery = 4;
  ac2.doubleValues = { ps::ComputedDoubleValues::PRESSURE };

  REQUIRE_NOTHROW(simulator.configAutoCorrelatorOutput({ ac1, ac2 }, 4, 8, 2));
  REQUIRE_NOTHROW(simulator.runSimulation(4, false));

  REQUIRE(std::filesystem::exists(file1));
  REQUIRE(std::filesystem::exists(file2));

  auto parseDataRows =
    [](const std::string& path) -> std::vector<std::pair<double, double>> {
    std::ifstream in(path);
    std::string line;
    std::vector<std::pair<double, double>> rows;
    while (std::getline(in, line)) {
      if (!line.empty() && line[0] != '#' && line.rfind("Step\t", 0) != 0) {
        const size_t tabPos = line.find('\t');
        REQUIRE(tabPos != std::string::npos);
        const double lag = std::stod(line.substr(0, tabPos));
        const double val = std::stod(line.substr(tabPos + 1));
        rows.emplace_back(lag, val);
      }
    }
    return rows;
  };

  // 4 steps with useEvery = 2 gives 2 samples (steps 2 and 4) -> 2 lag points
  // (0, 1)
  const std::vector<std::pair<double, double>> rows1 = parseDataRows(file1);
  const std::vector<std::pair<double, double>> rows2 = parseDataRows(file2);
  REQUIRE(rows1.size() == 2);
  REQUIRE(rows2.size() == 2);

  for (size_t i = 0; i < 2; ++i) {
    CHECK(std::isfinite(rows1[i].first));
    CHECK(std::isfinite(rows1[i].second));
    CHECK(std::isfinite(rows2[i].first));
    CHECK(std::isfinite(rows2[i].second));
  }

  CHECK(rows1[0].first >= 0.0);
  CHECK(rows1[1].first > rows1[0].first);
  CHECK(rows2[0].first >= 0.0);
  CHECK(rows2[1].first > rows2[0].first);

  const bool distinctValues =
    (std::abs(rows1[0].second - rows2[0].second) > 1e-12) ||
    (std::abs(rows1[1].second - rows2[1].second) > 1e-12);
  CHECK(distinctValues);
}

TEST_CASE(
  "DPD Simulator features, outputs, slipsprings, and serialization work",
  "[analysis][DPDSimulator][serialization]")
{
  // Build a small 2-chain + 1-crosslinker system in a 5x5x5 box
  pe::Universe u(5.0, 5.0, 5.0);
  u.addAtoms(
    { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13 },
    { 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2 },
    { 0.5, 1.2, 1.9, 2.6, 3.3, 4.0, 0.5, 1.2, 1.9, 2.6, 3.3, 4.0, 4.2 },
    { 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 1.1 },
    { 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 },
    { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
    { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
    { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 });
  u.addBonds({ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11 },
             { 2, 3, 4, 5, 6, 8, 9, 10, 11, 12 });
  u.resampleVelocities(0.0, 1.0, "fast_dpd_seed", false);

  pcd::DPDSimulator sim(u, 2, 9, false, "fast_dpd_sim");
  CHECK(sim.getSlipSpringBondType() == 9);
  CHECK(sim.getNumStepsMC() >= 0);
  CHECK(sim.getNumStepsDPD() >= 0);

  sim.configNumStepsMC(2);
  CHECK(sim.getNumStepsMC() == 2);
  sim.configNumStepsDPD(2);
  CHECK(sim.getNumStepsDPD() == 2);
  sim.configShiftPossibilityEmpty(true);
  CHECK(sim.getShiftPossibilityEmpty());
  sim.configShiftOneAtATime(true);
  CHECK(sim.getShiftOneAtATime());

  CHECK_THROWS(sim.configSlipspringHighCutoff(-1.0));
  CHECK_NOTHROW(sim.configSlipspringHighCutoff(2.0));
  CHECK_THROWS(sim.configSlipspringLowCutoff(3.0));
  CHECK_NOTHROW(sim.configSlipspringLowCutoff(0.3));
  CHECK_NOTHROW(sim.configAssumeBoxLargeEnough());

  CHECK(sim.getVolume() == Catch::Approx(125.0));
  CHECK(sim.getTemperature() > 0.0);
  CHECK_FALSE(sim.getVelocities().isZero());
  CHECK(sim.getBondLengths().size() == 10);
  CHECK(sim.computeBondLength(0) > 0.0);
  CHECK(sim.getStressTensor().rows() == 3);
  CHECK_NOTHROW(sim.validateState());
  CHECK_NOTHROW(sim.validateDebugState());
  CHECK_NOTHROW(sim.validateNeighbourlist(1.0));

  // Slip-springs & MSD
  CHECK_NOTHROW(sim.createSlipSprings(4, 9));
  CHECK_NOTHROW(sim.startMeasuringMSDForAtoms({ 1, 2, 3, 4 }));

  // Configure step, average, and restart outputs
  const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
  const std::string stepFile = (tmpDir / "pylimer_fast_dpd_step.txt").string();
  const std::string avgFile = (tmpDir / "pylimer_fast_dpd_avg.txt").string();
  const std::string restartFile =
    (tmpDir / "pylimer_fast_dpd_restart.bin").string();
  std::remove(stepFile.c_str());
  std::remove(avgFile.c_str());
  std::remove(restartFile.c_str());

  struct Cleanup
  {
    std::vector<std::string> paths;
    ~Cleanup()
    {
      for (const std::string& p : paths) {
        std::remove(p.c_str());
      }
    }
  } cleanup{ { stepFile, avgFile, restartFile } };

  ps::OutputConfiguration stepCfg;
  stepCfg.filename = stepFile;
  stepCfg.outputEvery = 2;
  stepCfg.intValues = {
    ps::ComputedIntValues::STEP,
    ps::ComputedIntValues::NUM_SHIFT,
    ps::ComputedIntValues::NUM_RELOC,
    ps::ComputedIntValues::NUM_ATOMS,
    ps::ComputedIntValues::NUM_EXTRA_ATOMS,
    ps::ComputedIntValues::NUM_BONDS,
    ps::ComputedIntValues::NUM_EXTRA_BONDS,
    ps::ComputedIntValues::NUM_BONDS_TO_FORM,
  };
  stepCfg.doubleValues = {
    ps::ComputedDoubleValues::TIME,        ps::ComputedDoubleValues::VOLUME,
    ps::ComputedDoubleValues::TEMPERATURE, ps::ComputedDoubleValues::PRESSURE,
    ps::ComputedDoubleValues::STRESS_XX,   ps::ComputedDoubleValues::GAMMA,
    ps::ComputedDoubleValues::RESIDUAL,    ps::ComputedDoubleValues::MEAN_B,
    ps::ComputedDoubleValues::MAX_B,       ps::ComputedDoubleValues::MSD,
  };
  std::vector<ps::OutputConfiguration> stepCfgs = { stepCfg };
  REQUIRE_NOTHROW(sim.configStepOutput(stepCfgs));

  ps::OutputConfiguration avgCfg;
  avgCfg.filename = avgFile;
  avgCfg.useEvery = 2;
  avgCfg.outputEvery = 4;
  avgCfg.intValues = { ps::ComputedIntValues::STEP };
  avgCfg.doubleValues = { ps::ComputedDoubleValues::TEMPERATURE,
                          ps::ComputedDoubleValues::MSD };
  REQUIRE_NOTHROW(sim.configAverageOutput({ avgCfg }));

#ifdef CEREALIZABLE
  sim.configRestartOutput(restartFile, 4);
#endif

  // Run 4 steps with MC enabled (exercises DPD integration, slipspring
  // relocation/shifting, step/average/restart output)
  REQUIRE_NOTHROW(sim.runSimulation(4, true));
  CHECK(std::filesystem::exists(stepFile));
  CHECK(std::filesystem::exists(avgFile));

  // Box deformation (immediate & gradual)
  CHECK_NOTHROW(sim.deformBoxImmediately(pe::Box(5.5, 5.5, 5.5)));
  CHECK(sim.getVolume() == Catch::Approx(5.5 * 5.5 * 5.5));
  sim.configBoxDeformation(pe::Box(6.0, 6.0, 6.0));
  CHECK_NOTHROW(sim.runSimulation(2, false));

  // Bond formation
  std::unordered_map<int, int> maxBondsPerType = { { 1, 2 }, { 2, 4 } };
  CHECK_NOTHROW(sim.configBondFormation(1, maxBondsPerType, 1.5, 1, 2, 1));
  CHECK(sim.getNrOfBondsToForm() == 1);
  CHECK_NOTHROW(sim.attemptBondFormation());

  // Reseed & serialization
  CHECK_NOTHROW(sim.reseedRandomness("another_seed"));
#ifdef CEREALIZABLE
  REQUIRE(std::filesystem::exists(restartFile));
  pcd::DPDSimulator sim2 = pcd::DPDSimulator::readRestartFile(restartFile);
  CHECK(sim2.getCoordinates().isApprox(sim2.getCoordinates()));
  CHECK(sim2.getVolume() > 0.0);
#endif
}

TEST_CASE("DPD Simulator slip-spring MC physics and edge cases",
          "[analysis][DPDSimulator]")
{
  SECTION("Defect-free network relocateSlipSprings does not underflow or crash")
  {
    // Closed ring of 6 beads: all atoms have functionality 2 -> chainEndIndices
    // is empty when allowRelocationInNetwork == false.
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4, 5, 6 },
               { 1, 1, 1, 1, 1, 1 },
               { 1.0, 2.0, 3.0, 3.0, 2.0, 1.0 },
               { 1.0, 1.0, 1.0, 2.0, 2.0, 2.0 },
               { 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 },
               { 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 3, 4, 5, 6 }, { 2, 3, 4, 5, 6, 1 });

    pcd::DPDSimulator sim(u, 2, 9, false, "defect_free_seed");
    sim.configSlipspringLowCutoff(0.5);
    sim.configSlipspringHighCutoff(2.5);
    REQUIRE(sim.createSlipSprings(2) == 2);
    REQUIRE_NOTHROW(sim.validateState());
    CHECK(sim.relocateSlipSprings(1.0) == 0);
    REQUIRE_NOTHROW(sim.validateState());
  }

  SECTION("Zero-velocity step 0 uses target kbT and kbT <= 0 is handled safely")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 1.0, 2.0, 1.0, 2.0 },
               { 1.0, 1.0, 2.0, 3.0 },
               { 1.0, 1.0, 1.0, 1.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 3 }, { 2, 4 });
    // Add slip-spring (type 9) between atom 1 and atom 3 (distance 1.0)
    u.addBonds(1, { 1 }, { 3 }, { 9 });

    pcd::DPDSimulator sim(u, 2, 9, false, "zero_vel_seed");
    CHECK(sim.getTemperature() == Catch::Approx(0.0));
    CHECK(sim.getTargetKbT() == Catch::Approx(1.0));
    sim.configNumStepsDPD(10);
    sim.configNumStepsMC(5);
    sim.configShiftOneAtATime(false);
    sim.configShiftPossibilityEmpty(false);

    // Negative kbT must throw
    CHECK_THROWS_AS(sim.shiftSlipSprings(-1.0), std::invalid_argument);
    CHECK_THROWS_AS(sim.relocateSlipSprings(-1.0), std::invalid_argument);

    // kbT == 0.0 must not divide by zero or accept uphill moves
    for (int i = 0; i < 50; ++i) {
      CHECK(sim.shiftSlipSprings(0.0) == 0);
    }
    CHECK_NOTHROW(sim.relocateSlipSprings(0.0));

    // Running simulation from zero initial velocities with MC enabled at step 0
    REQUIRE_NOTHROW(sim.runSimulation(2, true));
    REQUIRE_NOTHROW(sim.validateState());
  }

  SECTION("Slip-spring shift forwards kbT and uses 0.5 * k * r^2 energy")
  {
    // Two 2-bead chains:
    //   Chain A: atom 1 at (1, 1, 1) -- atom 2 at (2, 1, 1)
    //   Chain B: atom 3 at (1, 2, 1) -- atom 4 at (2, 3, 1)
    // Slip-spring initially between (1, 3): r0^2 = 1.0
    // Shifting both ends simultaneously always proposes (2, 4): r1^2 = 4.0
    // With k = 2.0: dU = 0.5 * k * (4.0 - 1.0) = 3.0.
    // At kbT = 3.0, acceptance probability = exp(-3.0 / 3.0) = exp(-1) ~=
    // 0.3679 (Without the 0.5 factor, it would be exp(-2) ~= 0.1353.)
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 1.0, 2.0, 1.0, 2.0 },
               { 1.0, 1.0, 2.0, 3.0 },
               { 1.0, 1.0, 1.0, 1.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 3 }, { 2, 4 });
    u.addBonds(1, { 1 }, { 3 }, { 9 });

    pcd::DPDSimulator sim(u, 2, 9, false, "detailed_balance_seed");
    sim.configSpringConstant(2.0);
    sim.configShiftOneAtATime(false);
    sim.configShiftPossibilityEmpty(false);

    const int numTrials = 2000;
    int numAccepted = 0;
    for (int trial = 0; trial < numTrials; ++trial) {
      const int accepted = sim.shiftSlipSprings(3.0);
      numAccepted += accepted;
      if (accepted == 1) {
        // Return move (2, 4) -> (1, 3) is strictly downhill (dU = -3.0)
        // and must always be accepted.
        REQUIRE(sim.shiftSlipSprings(3.0) == 1);
      }
    }
    const double acceptanceRate =
      static_cast<double>(numAccepted) / static_cast<double>(numTrials);
    CHECK_THAT(acceptanceRate,
               Catch::Matchers::WithinAbs(std::exp(-1.0), 0.05));

    // With kbT = 0.0, uphill move must never be accepted (verifies kbT is
    // forwarded rather than defaulting to 1.0)
    int acceptedAtZeroT = 0;
    for (int trial = 0; trial < 200; ++trial) {
      acceptedAtZeroT += sim.shiftSlipSprings(0.0);
    }
    CHECK(acceptedAtZeroT == 0);
  }

  SECTION("shiftOneAtATime handles spring collapse without stale partner state")
  {
    // Single 4-bead chain: 1 - 2 - 3 - 4.
    // Slip-spring between atom 1 (end) and atom 2: shifting partner A (atom 1)
    // deterministically moves it onto atom 2 (collapse: A == B), which must
    // trigger full relocation without operating on stale partner state.
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 1.0, 2.0, 3.0, 4.0 },
               { 1.0, 1.0, 1.0, 1.0 },
               { 1.0, 1.0, 1.0, 1.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 3 }, { 2, 3, 4 });
    u.addBonds(1, { 1 }, { 2 }, { 9 });

    pcd::DPDSimulator sim(u, 2, 9, false, "collapse_seed");
    sim.configSlipspringLowCutoff(0.5);
    sim.configSlipspringHighCutoff(2.5);
    sim.configShiftOneAtATime(true);
    sim.configShiftPossibilityEmpty(false);

    REQUIRE_NOTHROW(sim.shiftSlipSprings(1.0));
    REQUIRE_NOTHROW(sim.validateState());
  }

  SECTION("resetSlipSpringActivity covers last atom and bondType=0 sentinel")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3 },
               { 1, 1, 1 },
               { 1.0, 2.0, 3.0 },
               { 1.0, 1.0, 1.0 },
               { 1.0, 1.0, 1.0 },
               { 0, 0, 0 },
               { 0, 0, 0 },
               { 0, 0, 0 });
    // Normal bonds (1-2, 2-3) and duplicate slip-spring on last atom (2-3)
    u.addBonds(2, { 1, 2 }, { 2, 3 }, { 1, 1 });
    u.addBonds(1, { 2 }, { 3 }, { 7 });

    pcd::DPDSimulator sim(u, 2, 7, false, "penalty_and_bondtype_seed");
    REQUIRE_NOTHROW(sim.resetSlipSpringActivity());
    REQUIRE_NOTHROW(sim.validateState());

    // bondType = 0 sentinel should inherit slipspringBondType (7)
    sim.configSlipspringLowCutoff(0.5);
    sim.configSlipspringHighCutoff(2.5);
    REQUIRE(sim.createSlipSprings(1, 0) == 1);
    pe::Universe uAfterDefault = sim.getUniverse(true);
    const pe::EdgeList edgesDefault = uAfterDefault.getEdges();
    REQUIRE(edgesDefault.type.size() == 4);
    CHECK(edgesDefault.type.back() == 7);

    // Explicit non-zero bondType should be preserved
    REQUIRE(sim.createSlipSprings(1, 5) == 1);
    pe::Universe uAfterExplicit = sim.getUniverse(true);
    const pe::EdgeList edgesExplicit = uAfterExplicit.getEdges();
    REQUIRE(edgesExplicit.type.size() == 5);
    CHECK(edgesExplicit.type.back() == 5);
  }

  SECTION("PBC-crossing slip-spring shifts, partner swaps, and relocations "
          "preserve exact unwrapped bond vectors")
  {
    // Two chains crossing x = 0 / 10 periodic boundary:
    //   Chain A: 1 (9.2) -- 2 (9.8) -- 3 (0.4) -- 4 (1.0) at y = 1.0
    //   Chain B: 5 (9.2) -- 6 (9.8) -- 7 (0.4) -- 8 (1.0) at y = 2.0
    // Slip-spring initially between atom 2 (9.8, 1, 1) and atom 7 (0.4, 2, 1):
    // true minimum-image vector A->B is (+0.6, +1.0, 0.0), length^2 = 1.36.
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4, 5, 6, 7, 8 },
               { 1, 1, 1, 1, 1, 1, 1, 1 },
               { 9.2, 9.8, 0.4, 1.0, 9.2, 9.8, 0.4, 1.0 },
               { 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0 },
               { 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 },
               { 0, 0, 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 3, 5, 6, 7 }, { 2, 3, 4, 6, 7, 8 });
    u.addBonds(1, { 2 }, { 7 }, { 9 });

    // Compare tracked-offset PBC (default false) vs minimum-image PBC (true)
    // across both 2-end and 1-end shifts and relocations with identical RNG
    // seeds
    const bool oneAtATime = GENERATE(false, true);
    const double slTemp = GENERATE(1.0, 1.5);
    CAPTURE(oneAtATime, slTemp);

    pcd::DPDSimulator simTracked(u, 2, 9, false, "pbc_mc_seed", false);
    pcd::DPDSimulator simMic(u, 2, 9, false, "pbc_mc_seed", true);
    CHECK_FALSE(simTracked.assumesBoxLargeEnough());
    CHECK(simMic.assumesBoxLargeEnough());

    simTracked.configSlipspringLowCutoff(0.3);
    simTracked.configSlipspringHighCutoff(2.5);
    simTracked.configShiftOneAtATime(oneAtATime);
    simMic.configSlipspringLowCutoff(0.3);
    simMic.configSlipspringHighCutoff(2.5);
    simMic.configShiftOneAtATime(oneAtATime);

    REQUIRE(simTracked.getBondLengths().isApprox(simMic.getBondLengths()));

    for (int step = 0; step < 40; ++step) {
      const int sTracked = simTracked.shiftSlipSprings(slTemp);
      const int sMic = simMic.shiftSlipSprings(slTemp);
      CHECK(sTracked == sMic);
      REQUIRE_NOTHROW(simTracked.validateState());
      REQUIRE(
        simTracked.getBondLengths().isApprox(simMic.getBondLengths(), 1e-10));
      CHECK(simTracked.getBondLengths().maxCoeff() < 5.0);

      const int rTracked = simTracked.relocateSlipSprings(slTemp);
      const int rMic = simMic.relocateSlipSprings(slTemp);
      CHECK(rTracked == rMic);
      REQUIRE_NOTHROW(simTracked.validateState());
      REQUIRE(
        simTracked.getBondLengths().isApprox(simMic.getBondLengths(), 1e-10));
    }

    // Intra-chain PBC-crossing slip-spring where 2-end shift can swap A <-> B
    // or step newPartnerA onto oldPartnerB: chain 1 (9.2) - 2 (9.8) - 3 (0.4) -
    // 4 (1.0)
    pe::Universe uSwap(10.0, 10.0, 10.0);
    uSwap.addAtoms({ 1, 2, 3, 4 },
                   { 1, 1, 1, 1 },
                   { 9.2, 9.8, 0.4, 1.0 },
                   { 1.0, 1.0, 1.0, 1.0 },
                   { 1.0, 1.0, 1.0, 1.0 },
                   { 0, 0, 0, 0 },
                   { 0, 0, 0, 0 },
                   { 0, 0, 0, 0 });
    uSwap.addBonds({ 1, 2, 3 }, { 2, 3, 4 });
    uSwap.addBonds(1, { 2 }, { 3 }, { 9 });

    pcd::DPDSimulator simSwap(uSwap, 2, 9, false, "swap_pbc_seed", false);
    simSwap.configSlipspringLowCutoff(0.3);
    simSwap.configSlipspringHighCutoff(2.0);
    simSwap.configShiftOneAtATime(false);
    for (int step = 0; step < 30; ++step) {
      REQUIRE_NOTHROW(simSwap.shiftSlipSprings(2.0));
      REQUIRE_NOTHROW(simSwap.validateState());
      CHECK(simSwap.computeBondLength(3) < 2.5);
    }
  }

  SECTION("Collapse with no eligible relocation pairs reverts safely and "
          "input validation catches invalid parameters")
  {
    // Two beads far apart (distance 3.0) with highCutoff = 2.0:
    // collapse cannot find any candidate pair within (lowCutoff, highCutoff],
    // so it must revert cleanly rather than leaving a self-loop.
    pe::Universe uSparse(10.0, 10.0, 10.0);
    uSparse.addAtoms({ 1, 2 },
                     { 1, 1 },
                     { 1.0, 4.0 },
                     { 1.0, 1.0 },
                     { 1.0, 1.0 },
                     { 0, 0 },
                     { 0, 0 },
                     { 0, 0 });
    uSparse.addBonds({ 1 }, { 2 });
    uSparse.addBonds(1, { 1 }, { 2 }, { 9 });

    pcd::DPDSimulator simSparse(uSparse, 2, 9, false, "sparse_collapse_seed");
    simSparse.configSlipspringLowCutoff(0.5);
    simSparse.configSlipspringHighCutoff(2.0);
    simSparse.configShiftOneAtATime(true);
    simSparse.configShiftPossibilityEmpty(false);

    CHECK(simSparse.shiftSlipSprings(1.0) == 0);
    REQUIRE_NOTHROW(simSparse.validateState());
    CHECK(simSparse.computeBondLength(1) == Catch::Approx(3.0));

    // Validation & edge cases
    CHECK_THROWS_AS(simSparse.createSlipSprings(-1), std::invalid_argument);
    CHECK_THROWS_AS(simSparse.createSlipSprings(1, -1), std::invalid_argument);
    CHECK(simSparse.createSlipSprings(0) == 0);
    CHECK_THROWS_AS(simSparse.configSlipspringLowCutoff(-0.1),
                    std::invalid_argument);
    CHECK_THROWS_AS(simSparse.configSigma(-1.0), std::invalid_argument);
    CHECK_THROWS_AS(simSparse.configGamma(-1.0), std::invalid_argument);

    simSparse.configSigma(3.0);
    simSparse.configGamma(2.25);
    CHECK(simSparse.getTargetKbT() == Catch::Approx(2.0));

    simSparse.configAssumeBoxLargeEnough(true);
    CHECK(simSparse.assumesBoxLargeEnough());
    simSparse.configAssumeBoxLargeEnough(false);
    CHECK_FALSE(simSparse.assumesBoxLargeEnough());

    CHECK(pcd::DPDSimulator::computeTemperature(Eigen::VectorXd(0)) ==
          Catch::Approx(0.0));
  }
}

TEST_CASE("DPD Simulator regression tests for correctness fixes",
          "[analysis][DPDSimulator]")
{
  SECTION("computeForces uses cutoff in DPD weight function")
  {
    const double r = GENERATE(1.5, take(5, random(0.1, 1.9)), 2.0, 2.5);
    CAPTURE(r);

    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { 1.0, 1.0 + r },
               { 1.0, 1.0 },
               { 1.0, 1.0 },
               { 0, 0 },
               { 0, 0 },
               { 0, 0 });
    pcd::DPDSimulator sim(u, 2, 9, false, "cutoff_test_seed");
    sim.configA(25.0);
    sim.configSigma(0.0);
    sim.configSpringConstant(0.0);

    Eigen::VectorXd forces = Eigen::VectorXd::Zero(6);
    Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
    pylimer_tools::utils::PerformanceTimer<static_cast<size_t>(
      pcd::DPDPerformanceSections::NUM_PERFORMANCE_SECTIONS)>
      timer;

    const double cutoff = 2.0;
    const double pressure = sim.computeForces(forces,
                                              stress,
                                              sim.getCoordinates(),
                                              sim.getVelocities(),
                                              timer,
                                              0.06,
                                              cutoff);
    // w = max(0, 1 - r / cutoff) => F = 25 * w
    const double expectedForce =
      (r < cutoff) ? (25.0 * (1.0 - r / cutoff)) : 0.0;
    CHECK(forces[0] == Catch::Approx(-expectedForce));
    CHECK(forces[3] == Catch::Approx(expectedForce));
    CHECK(pressure == Catch::Approx(expectedForce * r / (3.0 * 1000.0)));
    CHECK_THROWS_AS(sim.computeForces(forces,
                                      stress,
                                      sim.getCoordinates(),
                                      sim.getVelocities(),
                                      timer,
                                      0.06,
                                      0.0),
                    std::invalid_argument);
  }

  SECTION("getTargetKbT matches sigma^2 / (2 * gamma)")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { 1.0, 2.0 },
               { 1.0, 1.0 },
               { 1.0, 1.0 },
               { 0, 0 },
               { 0, 0 },
               { 0, 0 });
    pcd::DPDSimulator sim(u, 2, 9, false, "kbt_test_seed");

    const double sigma = GENERATE(take(5, random(0.5, 5.0)));
    const double gamma = GENERATE(take(5, random(0.5, 5.0)));
    CAPTURE(sigma, gamma);

    sim.configSigma(sigma);
    sim.configGamma(gamma);
    CHECK(sim.getTargetKbT() == Catch::Approx((sigma * sigma) / (2.0 * gamma)));
  }

  SECTION("OpenMP random RNG seeding uniqueness and serialization")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 1.0, 1.5, 2.0, 2.5 },
               { 1.0, 1.0, 1.0, 1.0 },
               { 1.0, 1.0, 1.0, 1.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });

#ifdef OPENMP_FOUND
    const int nrOfThreads = 2;
#else
    const int nrOfThreads = 1;
#endif
    pcd::DPDSimulator simA(u, 2, 9, false, "");
    pcd::DPDSimulator simB(u, 2, 9, false, "");
    simA.configA(0.0);
    simB.configA(0.0);
    simA.configSigma(3.0);
    simB.configSigma(3.0);
    simA.setNumOmpThreads(nrOfThreads);
    simB.setNumOmpThreads(nrOfThreads);
    simA.runSimulation(5, false);
    simB.runSimulation(5, false);
    CHECK_FALSE(simA.getCoordinates().isApprox(simB.getCoordinates(), 1e-12));

#ifdef CEREALIZABLE
    pcd::DPDSimulator simMulti(u, 2, 9, false, "");
    simMulti.setNumOmpThreads(nrOfThreads);
    const std::string restartMultiFile =
      (std::filesystem::temp_directory_path() / "dpd_omp_multi_restart.bin")
        .string();
    simMulti.writeRestartFile(restartMultiFile);
    pcd::DPDSimulator simMultiLoaded =
      pcd::DPDSimulator::readRestartFile(restartMultiFile);
    std::filesystem::remove(restartMultiFile);
    CHECK(simMultiLoaded.getNumOmpThreads() == nrOfThreads);

    pcd::DPDSimulator sim1(u, 2, 9, false, "omp_restart_seed");
    sim1.setNumOmpThreads(1);
    sim1.configA(0.0);
    sim1.configSigma(3.0);
    sim1.runSimulation(5, false);

    const std::string restartFile =
      (std::filesystem::temp_directory_path() / "dpd_omp_restart_test.bin")
        .string();
    sim1.writeRestartFile(restartFile);
    pcd::DPDSimulator sim2 = pcd::DPDSimulator::readRestartFile(restartFile);
    std::filesystem::remove(restartFile);

    CHECK(sim2.getNumOmpThreads() == 1);
    sim1.runSimulation(5, false);
    sim2.runSimulation(5, false);
    CHECK(sim1.getCoordinates().isApprox(sim2.getCoordinates(), 1e-12));
    CHECK(sim1.getVelocities().isApprox(sim2.getVelocities(), 1e-12));
#endif
  }

  SECTION("attemptBondFormation prevents duplicate parallel covalent bonds")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2 },
               { 2, 1 },
               { 1.0, 1.5 },
               { 1.0, 1.0 },
               { 1.0, 1.0 },
               { 0, 0 },
               { 0, 0 },
               { 0, 0 });
    u.addBonds({ 1 }, { 2 });

    pcd::DPDSimulator sim(u, 2, 9, false, "no_dup_bond_seed");
    const std::unordered_map<int, int> maxBonds = { { 1, 4 }, { 2, 4 } };
    sim.configBondFormation(5, maxBonds, 1.0, 1, 2, 1);
    sim.attemptBondFormation();

    CHECK(sim.getNumBonds() == 1);
    CHECK(sim.getNumBondsToForm() == 5);
    REQUIRE_NOTHROW(sim.validateState());
  }

  SECTION("addBond keeps relocation targets consistent with "
          "allowRelocationInNetwork")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    // 1(type 2, xlink) - 2(type 1) - 3(type 1) - 4(type 1), plus isolated
    // 5(type 2)
    u.addAtoms({ 1, 2, 3, 4, 5 },
               { 2, 1, 1, 1, 2 },
               { 1.0, 1.5, 2.0, 2.5, 3.0 },
               { 1.0, 1.0, 1.0, 1.0, 1.0 },
               { 1.0, 1.0, 1.0, 1.0, 1.0 },
               { 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 3 }, { 2, 3, 4 });

    pcd::DPDSimulator sim(u, 2, 9, false, "reloc_addbond_seed");
    sim.configAllowRelocationInNetwork(true);
    REQUIRE_NOTHROW(sim.validateState());

    // Bond xlink 0 to chain-end bead 3: xlink 0 becomes f=2 (no longer target),
    // bead 3 becomes f=2 bonded to xlink (still target).
    sim.addEdge(0, 3, 1);
    REQUIRE_NOTHROW(sim.validateState());

    // Bond xlink 4 to bead 1: bead 1 becomes f=3 (no longer target).
    sim.addEdge(4, 1, 1);
    REQUIRE_NOTHROW(sim.validateState());
  }

  SECTION("Interrupted box deformation does not snap to target box")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 1.0, 2.0, 3.0, 4.0 },
               { 1.0, 1.0, 1.0, 1.0 },
               { 1.0, 1.0, 1.0, 1.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 3 }, { 2, 4 });

    pcd::DPDSimulator sim(u, 2, 9, false, "interrupt_deform_seed");
    const pe::Box targetBox(20.0, 20.0, 20.0);
    sim.configBoxDeformation(targetBox);

    bool cleanupCalled = false;
    sim.runSimulation(
      10,
      false,
      [&]() { return sim.getCurrentTimestep() >= 3; },
      [&]() { cleanupCalled = true; });

    CHECK(cleanupCalled);
    CHECK(sim.getCurrentTimestep() == 3);
    CHECK(sim.getVolume() > 1000.0);
    CHECK(sim.getVolume() < 8000.0);

    // Completing a subsequent run finishes the pending deformation
    sim.runSimulation(5, false);
    CHECK(sim.getVolume() == Catch::Approx(8000.0));
  }

  SECTION("Triclinic & large-shear deformation ramp preserves PBC and stress")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4, 5, 6 },
               { 1, 1, 1, 1, 1, 1 },
               { 1.0, 2.5, 4.0, 5.5, 7.0, 8.5 },
               { 2.0, 2.2, 6.0, 6.3, 9.0, 9.4 },
               { 5.0, 5.1, 5.0, 5.2, 5.0, 4.8 },
               { 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0 });
    u.addBonds({ 1, 3, 5 }, { 2, 4, 6 });

    pcd::DPDSimulator sim(u, 2, 9, false, "triclinic_ramp_seed");
    const pe::Box targetSheared =
      pe::Box(10.0, 10.0, 10.0).withSimpleShear(1.2, pe::ShearPlane::XY);
    sim.configBoxDeformation(targetSheared);
    REQUIRE_NOTHROW(sim.runSimulation(10, true));
    REQUIRE_NOTHROW(sim.validateState());
    REQUIRE_NOTHROW(sim.validateNeighbourlist(1.0));
    CHECK(sim.getVolume() == Catch::Approx(1000.0));

    const pe::Box targetTriclinic =
      targetSheared.withSimpleShear(0.35, pe::ShearPlane::XZ);
    sim.configBoxDeformation(targetTriclinic);
    REQUIRE_NOTHROW(sim.runSimulation(5, true));
    REQUIRE_NOTHROW(sim.validateState());
    REQUIRE_NOTHROW(sim.validateNeighbourlist(1.0));

    const pe::Universe exported = sim.getUniverse(false);
    CHECK(exported.getBox() == targetTriclinic);
    CHECK(exported.getUnwrappedVertexCoordinates(exported.getBox())
            .isApprox(sim.getCoordinates(), 1e-11));
  }

  SECTION(
    "getUniverse exports wrapped coordinates, image flags, and velocities")
  {
    const int nx = GENERATE(-2, 0, 1, 3);
    const int ny = -nx;
    const int nz = nx + 1;
    const double x = GENERATE(take(4, random(0.5, 9.5)));
    const double vx = GENERATE(take(4, random(-2.0, 2.0)));
    CAPTURE(nx, ny, nz, x, vx);

    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { x, 7.0 },
               { 7.0, 3.0 },
               { 5.2, 1.0 },
               { nx, 0 },
               { ny, 0 },
               { nz, 0 },
               { { "vx", { vx, -vx } },
                 { "vy", { -0.5, 0.5 } },
                 { "vz", { 0.75, -0.75 } } });
    u.addBonds({ 1 }, { 2 });

    pcd::DPDSimulator sim(u, 2, 9, false, "get_universe_seed");
    const pe::Universe exported = sim.getUniverse();

    const std::vector<double> xs = exported.getPropertyValues<double>("x");
    const std::vector<double> ys = exported.getPropertyValues<double>("y");
    const std::vector<double> zs = exported.getPropertyValues<double>("z");
    const std::vector<int> nxs = exported.getPropertyValues<int>("nx");
    const std::vector<int> nys = exported.getPropertyValues<int>("ny");
    const std::vector<int> nzs = exported.getPropertyValues<int>("nz");

    CHECK(xs[0] == Catch::Approx(x));
    CHECK(ys[0] == Catch::Approx(7.0));
    CHECK(zs[0] == Catch::Approx(5.2));
    CHECK(nxs[0] == nx);
    CHECK(nys[0] == ny);
    CHECK(nzs[0] == nz);

    const Eigen::VectorXd unwrapped =
      exported.getUnwrappedVertexCoordinates(exported.getBox());
    CHECK(unwrapped.isApprox(sim.getCoordinates(), 1e-12));

    const std::vector<double> vxs = exported.getPropertyValues<double>("vx");
    const std::vector<double> vys = exported.getPropertyValues<double>("vy");
    const std::vector<double> vzs = exported.getPropertyValues<double>("vz");
    CHECK(vxs[0] == Catch::Approx(vx));
    CHECK(vys[0] == Catch::Approx(-0.5));
    CHECK(vzs[0] == Catch::Approx(0.75));
  }

  SECTION("Simple-sheared box slip-springs, bond formation, and getUniverse "
          "preserve Lees-Edwards PBC")
  {
    pe::Box shearedBox(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
    shearedBox.applySimpleShear(0.6, 0); // x sheared by y: shift = +6.0 per Ly
    pe::Universe u(shearedBox);
    // Chain 1 near y=0.2 (x ~ 1.0), Chain 2 near y=9.8 (across sheared
    // y-boundary: periodic image of (1.0, 0.2, 5.0) at y+10 is
    // (7.0, 10.2, 5.0), so at y=9.9 x=6.9 is at true PBC distance ~0.32!)
    u.addAtoms(
      { 1, 2, 3, 4, 5, 6 },
      { 1, 1, 1, 1, 3, 3 }, // atoms 5-6 are an inert solvent dimer (type 3)
      { 1.0, 1.5, 6.9, 7.4, 5.0, 5.6 },
      { 0.2, 0.2, 9.9, 9.9, 5.0, 5.0 },
      { 5.0, 5.0, 5.0, 5.0, 5.0, 5.0 },
      { 0, 0, 0, 0, 0, 0 },
      { 0, 0, 0, 0, 0, 0 },
      { 0, 0, 0, 0, 0, 0 });
    u.addBonds({ 1, 3, 5 }, { 2, 4, 6 });

    pcd::DPDSimulator sim(u, 2, 9, false, "sheared_dpd_seed", false);
    sim.configSlipspringLowCutoff(0.1);
    sim.configSlipspringHighCutoff(1.5);

    // Slip-spring creation, relocation, and shifting across sheared boundary
    const int nCreated = sim.createSlipSprings(2);
    CHECK(nCreated >= 1);
    REQUIRE_NOTHROW(sim.relocateSlipSprings(1.0));
    REQUIRE_NOTHROW(sim.shiftSlipSprings(1.0));
    REQUIRE_NOTHROW(sim.validateState());
    REQUIRE_NOTHROW(sim.validateNeighbourlist(1.5));

    // Bond formation omitting inert solvent type 3 from maxBondsPerType map
    std::unordered_map<int, int> maxBonds = { { 1, 2 } };
    REQUIRE_NOTHROW(sim.configBondFormation(1, maxBonds, 1.2, 1, 1, 1));
    REQUIRE_NOTHROW(sim.attemptBondFormation());
    CHECK(sim.getNumBonds() == 4);

    // Run a few steps so atoms diffuse across sheared periodic boundaries, then
    // check getUniverse wrapped/unwrapped round-trip & minimum-image distances
    REQUIRE_NOTHROW(sim.runSimulation(5, true));
    const pe::Universe exported = sim.getUniverse(false);
    const Eigen::VectorXd unwrapped =
      exported.getUnwrappedVertexCoordinates(exported.getBox());
    CHECK(unwrapped.isApprox(sim.getCoordinates(), 1e-12));
    const std::vector<pe::Atom> atoms = exported.getAtoms();
    REQUIRE(atoms.size() == 6);
    for (size_t idxA = 0; idxA < atoms.size(); ++idxA) {
      for (size_t idxB = idxA + 1; idxB < atoms.size(); ++idxB) {
        const pe::Atom& a = atoms[idxA];
        const pe::Atom& b = atoms[idxB];
        Eigen::Vector3d rawDiff = b.getUnwrappedCoordinates(exported.getBox()) -
                                  a.getUnwrappedCoordinates(exported.getBox());
        exported.getBox().handlePBC(rawDiff);
        CHECK(a.vectorTo(b, exported.getBox()).isApprox(rawDiff, 1e-11));
      }
    }
  }

  SECTION("Validation rejects invalid step counts, timesteps, and bonds")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { 1.0, 2.0 },
               { 1.0, 2.0 },
               { 1.0, 2.0 },
               { 0, 0 },
               { 0, 0 },
               { 0, 0 });
    pcd::DPDSimulator sim(u, 2, 9, false, "val_seed");
    CHECK_THROWS_AS(sim.configNumStepsDPD(0), std::invalid_argument);
    CHECK_THROWS_AS(sim.configNumStepsMC(-1), std::invalid_argument);
    const double badTimeStep = GENERATE(0.0, -0.05);
    CAPTURE(badTimeStep);
    CHECK_THROWS_AS(sim.configTimeStep(badTimeStep), std::invalid_argument);
    CHECK_THROWS_AS(sim.runSimulation(-1, false), std::invalid_argument);
    CHECK_THROWS_AS(sim.addEdge(0, 0, 1), std::invalid_argument);
    const std::tuple<int, int> outOfRangeBond =
      GENERATE(table<int, int>({ { -1, 1 }, { 0, 5 } }));
    CAPTURE(outOfRangeBond);
    CHECK_THROWS_AS(
      sim.addEdge(std::get<0>(outOfRangeBond), std::get<1>(outOfRangeBond), 1),
      std::out_of_range);
  }
}

namespace {
/** Return the (from, to) atom IDs of all bonds of the given type. */
std::vector<std::pair<long int, long int>>
bondsOfType(const pe::Universe& u, const int bondType)
{
  const pe::BondList bonds = u.getBonds();
  std::vector<std::pair<long int, long int>> result;
  for (size_t b = 0; b < bonds.size(); ++b) {
    if (bonds.type[b] == bondType) {
      result.emplace_back(static_cast<long int>(bonds.from[b]),
                          static_cast<long int>(bonds.to[b]));
    }
  }
  return result;
}
}

TEST_CASE("DPD Simulator supports the procedures of the reference papers",
          "[analysis][DPDSimulator]")
{
  SECTION("Bond rest length (Nikunen et al. 2007)")
  {
    const double r = GENERATE(0.5, 0.95, 1.4);
    CAPTURE(r);
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { 1.0, 1.0 + r },
               { 1.0, 1.0 },
               { 1.0, 1.0 },
               { 0, 0 },
               { 0, 0 },
               { 0, 0 });
    u.addBonds({ 1 }, { 2 });
    pcd::DPDSimulator sim(u, 2, 9, false, "rest_length_seed");
    sim.configA(0.0);
    sim.configSigma(0.0);
    sim.configSpringConstant(200.0);
    CHECK_THROWS_AS(sim.configBondRestLength(-1.0), std::invalid_argument);
    sim.configBondRestLength(0.95);
    CHECK(sim.getBondRestLength() == Catch::Approx(0.95));

    Eigen::VectorXd forces = Eigen::VectorXd::Zero(6);
    Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
    pcd::DPDPerformanceTimer timer;
    const double pressure = sim.computeForces(
      forces, stress, sim.getCoordinates(), sim.getVelocities(), timer);
    // F_on_1 = k (r - r0) towards atom 2
    const double expected = 200.0 * (r - 0.95);
    CHECK(forces[0] == Catch::Approx(expected).margin(1e-9));
    CHECK(forces[3] == Catch::Approx(-expected).margin(1e-9));
    CHECK(stress(0, 0) == Catch::Approx(-expected * r / 1000.0).margin(1e-12));
    CHECK(pressure == Catch::Approx(-expected * r / 3000.0).margin(1e-12));
  }

  SECTION("Per-type repulsion a_ij (Groot & Warren 1997)")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3 },
               { 1, 2, 1 },
               { 1.0, 1.5, 5.0 },
               { 1.0, 1.0, 5.0 },
               { 1.0, 1.0, 5.0 },
               { 0, 0, 0 },
               { 0, 0, 0 },
               { 0, 0, 0 });
    pcd::DPDSimulator sim(u, 2, 9, false, "pair_a_seed");
    sim.configSigma(0.0);
    sim.configA(25.0);
    sim.configPairA(2, 1, 40.0);
    CHECK(sim.getPairA(1, 2) == Catch::Approx(40.0));
    CHECK(sim.getPairA(1, 1) == Catch::Approx(25.0));
    // the global A only changes pairs without an override
    sim.configA(30.0);
    CHECK(sim.getPairA(1, 2) == Catch::Approx(40.0));
    CHECK(sim.getPairA(2, 2) == Catch::Approx(30.0));

    Eigen::VectorXd forces = Eigen::VectorXd::Zero(9);
    Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
    pcd::DPDPerformanceTimer timer;
    sim.computeForces(
      forces, stress, sim.getCoordinates(), sim.getVelocities(), timer);
    CHECK(forces[0] == Catch::Approx(-40.0 * 0.5));
    CHECK(forces[3] == Catch::Approx(40.0 * 0.5));

    sim.clearPairA();
    sim.computeForces(
      forces, stress, sim.getCoordinates(), sim.getVelocities(), timer);
    CHECK(forces[0] == Catch::Approx(-30.0 * 0.5));
  }

  SECTION("Conservative-only virial (Groot & Warren 1997)")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { 1.0, 1.5 },
               { 1.0, 1.0 },
               { 1.0, 1.0 },
               { 0, 0 },
               { 0, 0 },
               { 0, 0 },
               { { "vx", { 1.0, -1.0 } },
                 { "vy", { 0.0, 0.0 } },
                 { "vz", { 0.0, 0.0 } } });
    pcd::DPDSimulator sim(u, 2, 9, false, "virial_seed");
    sim.configSigma(0.0);
    sim.configGamma(4.5);
    sim.configA(25.0);

    Eigen::VectorXd forces = Eigen::VectorXd::Zero(6);
    Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
    pcd::DPDPerformanceTimer timer;
    const double pAll = sim.computeForces(
      forces, stress, sim.getCoordinates(), sim.getVelocities(), timer);
    sim.configPairVirialContribution(
      pcd::PairVirialContribution::CONSERVATIVE_ONLY);
    const Eigen::VectorXd forcesAll = forces;
    const double pCons = sim.computeForces(
      forces, stress, sim.getCoordinates(), sim.getVelocities(), timer);
    // the forces stay the same, only the virial changes
    CHECK(forces.isApprox(forcesAll));
    const double w = 0.5;
    // r_ij = r_1 - r_2 = -0.5 x, v_ij = 2 x -> e . v = -2
    const double fCons = 25.0 * w;
    const double fAll = fCons - 4.5 * w * w * (-2.0);
    CHECK(pCons == Catch::Approx(fCons * 0.5 / 3000.0));
    CHECK(pAll == Catch::Approx(fAll * 0.5 / 3000.0));
  }

  SECTION("Solvent beads never anchor slip-springs (Masubuchi et al. 2016)")
  {
    // two 4-bead chains plus free solvent beads all around them
    pe::Universe u(4.0, 4.0, 4.0);
    std::vector<pe::AtomId> ids;
    std::vector<int> types;
    std::vector<double> xs, ys, zs;
    std::vector<int> zeros;
    for (int c = 0; c < 2; ++c) {
      for (int b = 0; b < 4; ++b) {
        ids.push_back(static_cast<pe::AtomId>(ids.size() + 1));
        types.push_back(1);
        xs.push_back(0.5 + 0.8 * b);
        ys.push_back(1.0 + 1.0 * c);
        zs.push_back(2.0);
      }
    }
    for (int s = 0; s < 40; ++s) {
      ids.push_back(static_cast<pe::AtomId>(ids.size() + 1));
      types.push_back(3);
      xs.push_back(0.1 * s);
      ys.push_back(0.37 * s - 4.0 * std::floor(0.37 * s / 4.0));
      zs.push_back(0.53 * s - 4.0 * std::floor(0.53 * s / 4.0));
    }
    zeros.assign(ids.size(), 0);
    u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
    u.addBonds({ 1, 2, 3, 5, 6, 7 }, { 2, 3, 4, 6, 7, 8 });

    pcd::DPDSimulator sim(u, 2, 9, false, "solvent_seed");
    sim.setNumOmpThreads(1);
    sim.configNumStepsDPD(5);
    sim.configNumStepsMC(5);
    sim.configSlipspringLowCutoff(0.0);
    sim.configSlipspringHighCutoff(2.5);
    sim.createSlipSprings(4);
    REQUIRE(sim.getNumSlipSprings() > 0);
    REQUIRE_NOTHROW(sim.runSimulation(100, true));
    REQUIRE_NOTHROW(sim.validateState());
    for (const auto& [from, to] : bondsOfType(sim.getUniverse(true), 9)) {
      CHECK(from <= 8);
      CHECK(to <= 8);
    }
  }

  SECTION("MC cadence follows the global step (Langeloth et al. 2013)")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 1.0, 2.0, 1.0, 2.0 },
               { 1.0, 1.0, 2.0, 2.0 },
               { 1.0, 1.0, 1.0, 1.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 3 }, { 2, 4 });
    u.addBonds(1, { 1 }, { 3 }, { 9 });
    pcd::DPDSimulator simOnce(u, 2, 9, false, "cadence_seed");
    pcd::DPDSimulator simChunked(u, 2, 9, false, "cadence_seed");
    for (pcd::DPDSimulator* sim : { &simOnce, &simChunked }) {
      sim->setNumOmpThreads(1);
      sim->configNumStepsDPD(10);
      sim->configNumStepsMC(3);
    }
    simOnce.runSimulation(20, true);
    for (int chunk = 0; chunk < 4; ++chunk) {
      simChunked.runSimulation(5, true);
    }
    CHECK(simChunked.getCurrentTimestep() == 20);
    // identical RNG consumption <=> MC ran at the same (global) steps
    CHECK(simChunked.getCoordinates().isApprox(simOnce.getCoordinates()));
    CHECK(bondsOfType(simChunked.getUniverse(true), 9) ==
          bondsOfType(simOnce.getUniverse(true), 9));
  }

  SECTION("Collapsing shifts can be rejected (Schneider et al. 2021)")
  {
    // chain 1-2-3 with an intra-chain slip-spring 1-3, plus a far chain 4-5-6
    pe::Universe u(20.0, 20.0, 20.0);
    u.addAtoms({ 1, 2, 3, 4, 5, 6 },
               { 1, 1, 1, 1, 1, 1 },
               { 1.0, 1.8, 2.6, 11.0, 11.8, 12.6 },
               { 1.0, 1.0, 1.0, 11.0, 11.0, 11.0 },
               { 1.0, 1.0, 1.0, 11.0, 11.0, 11.0 },
               { 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 4, 5 }, { 2, 3, 5, 6 });
    u.addBonds(1, { 1 }, { 3 }, { 9 });
    pcd::DPDSimulator sim(u, 2, 9, false, "collapse_seed");
    sim.configSlipspringLowCutoff(0.0);
    sim.configShiftOneAtATime(true);
    sim.configSlipSpringCollapseHandling(
      pcd::SlipSpringCollapseHandling::REJECT);
    CHECK(sim.getSlipSpringCollapseHandling() ==
          pcd::SlipSpringCollapseHandling::REJECT);
    for (int i = 0; i < 500; ++i) {
      sim.shiftSlipSprings(1000.0);
      const auto springs = bondsOfType(sim.getUniverse(true), 9);
      REQUIRE(springs.size() == 1);
      // rejected collapses keep the slip-spring on its chain
      REQUIRE(springs[0].first <= 3);
      REQUIRE(springs[0].second <= 3);
      REQUIRE(springs[0].first != springs[0].second);
    }
  }

  SECTION("Intramolecular bond formation can be forbidden")
  {
    // two parallel 6-bead chains 1 apart, all within reach of each other
    pe::Universe u(20.0, 20.0, 20.0);
    std::vector<pe::AtomId> ids;
    std::vector<double> xs, ys;
    for (int c = 0; c < 2; ++c) {
      for (int b = 0; b < 6; ++b) {
        ids.push_back(static_cast<pe::AtomId>(ids.size() + 1));
        xs.push_back(1.0 + 0.5 * b);
        ys.push_back(1.0 + 0.6 * c);
      }
    }
    const std::vector<int> types(ids.size(), 1);
    const std::vector<double> zs(ids.size(), 1.0);
    const std::vector<int> zeros(ids.size(), 0);
    u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
    u.addBonds({ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11 },
               { 2, 3, 4, 5, 6, 8, 9, 10, 11, 12 });
    pcd::DPDSimulator sim(u, 2, 9, false, "intramolecular_seed");
    sim.configSigma(0.0);
    sim.configA(0.0);
    sim.configSpringConstant(0.0);
    sim.configBondFormation(4, { { 1, 3 } }, 1.2, 1, 1, 1, false);
    sim.runSimulation(1, false);
    CHECK(sim.getNrOfBondsToForm() == 0);
    for (const auto& [from, to] :
         bondsOfType(sim.getUniverse(false), /*newBondType=*/3)) {
      CHECK((from <= 6) != (to <= 6));
    }
  }
}

namespace {
pe::Universe
buildDeterministicDPDTestUniverse(const pe::Box& box, const int numAtoms)
{
  pe::Universe u(box);
  std::vector<pe::AtomId> ids;
  std::vector<int> types;
  std::vector<double> xs;
  std::vector<double> ys;
  std::vector<double> zs;
  std::vector<int> zeros(static_cast<size_t>(numAtoms), 0);
  std::vector<double> vxs;
  std::vector<double> vys;
  std::vector<double> vzs;
  ids.reserve(static_cast<size_t>(numAtoms));
  types.reserve(static_cast<size_t>(numAtoms));
  xs.reserve(static_cast<size_t>(numAtoms));
  ys.reserve(static_cast<size_t>(numAtoms));
  zs.reserve(static_cast<size_t>(numAtoms));
  vxs.reserve(static_cast<size_t>(numAtoms));
  vys.reserve(static_cast<size_t>(numAtoms));
  vzs.reserve(static_cast<size_t>(numAtoms));

  std::mt19937 rng(20260101);
  std::uniform_real_distribution<double> fracDist(0.0, 1.0);
  std::uniform_real_distribution<double> velDist(-1.0, 1.0);
  const Eigen::Matrix3d H = box.getCellMatrix();
  const Eigen::Vector3d origin = box.getOrigin();

  for (int i = 0; i < numAtoms; ++i) {
    const Eigen::Vector3d frac(fracDist(rng), fracDist(rng), fracDist(rng));
    const Eigen::Vector3d pos = origin + H * frac;
    ids.push_back(static_cast<pe::AtomId>(i + 1));
    types.push_back((i % 7 == 0) ? 2 : 1);
    xs.push_back(pos[0]);
    ys.push_back(pos[1]);
    zs.push_back(pos[2]);
    vxs.push_back(velDist(rng));
    vys.push_back(velDist(rng));
    vzs.push_back(velDist(rng));
  }
  const std::unordered_map<std::string, std::vector<double>> vels = {
    { "vx", std::move(vxs) }, { "vy", std::move(vys) }, { "vz", std::move(vzs) }
  };
  u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros, vels);
  return u;
}
} // namespace

TEST_CASE("DPD Simulator Verlet skin caches pairs and matches zero-skin forces",
          "[analysis][DPDSimulator][verlet]")
{
  const pe::Box box(0.0, 8.0, 0.0, 8.0, 0.0, 8.0);
  const pe::Universe u = buildDeterministicDPDTestUniverse(box, 600);

  pcd::DPDSimulator simVerlet(u, 2, 9, false, "verlet_seed");
  pcd::DPDSimulator simDirect(u, 2, 9, false, "verlet_seed");

  for (pcd::DPDSimulator* sim : { &simVerlet, &simDirect }) {
    sim->setNumOmpThreads(1);
    sim->configA(25.0);
    sim->configSigma(0.0);
    sim->configGamma(4.5);
    sim->configSpringConstant(0.0);
    sim->configTimeStep(0.005);
  }
  simVerlet.configVerletSkin(0.4);
  simDirect.configVerletSkin(0.0);
  CHECK(simVerlet.getVerletSkin() == Catch::Approx(0.4));
  CHECK(simDirect.getVerletSkin() == Catch::Approx(0.0));
  CHECK_THROWS_AS(simVerlet.configVerletSkin(-0.1), std::invalid_argument);
  CHECK_THROWS_AS(
    simVerlet.configVerletSkin(std::numeric_limits<double>::quiet_NaN()),
    std::invalid_argument);

  simVerlet.refreshCurrentState();
  simDirect.refreshCurrentState();

  const size_t rebuildsBefore = simVerlet.getVerletRebuildCount();
  Eigen::VectorXd fVerlet = Eigen::VectorXd::Zero(3 * 600);
  Eigen::VectorXd fDirect = Eigen::VectorXd::Zero(3 * 600);
  Eigen::Matrix3d sVerlet = Eigen::Matrix3d::Zero();
  Eigen::Matrix3d sDirect = Eigen::Matrix3d::Zero();
  pcd::DPDPerformanceTimer timer;

  const int nSteps = 60;
  for (int step = 0; step < nSteps; ++step) {
    simVerlet.runSimulation(1, false);
    simDirect.runSimulation(1, false);
    REQUIRE(
      simVerlet.getCoordinates().isApprox(simDirect.getCoordinates(), 1e-11));
    REQUIRE(
      simVerlet.getVelocities().isApprox(simDirect.getVelocities(), 1e-11));
    REQUIRE(
      simVerlet.getStressTensor().isApprox(simDirect.getStressTensor(), 1e-11));

    const double pVerlet = simVerlet.computeForces(fVerlet,
                                                   sVerlet,
                                                   simVerlet.getCoordinates(),
                                                   simVerlet.getVelocities(),
                                                   timer,
                                                   0.005,
                                                   1.0);
    const double pDirect = simDirect.computeForces(fDirect,
                                                   sDirect,
                                                   simDirect.getCoordinates(),
                                                   simDirect.getVelocities(),
                                                   timer,
                                                   0.005,
                                                   1.0);
    CHECK(fVerlet.isApprox(fDirect, 1e-12));
    CHECK(sVerlet.isApprox(sDirect, 1e-12));
    CHECK(pVerlet == Catch::Approx(pDirect).margin(1e-12));
  }

  const size_t rebuildsDuring =
    simVerlet.getVerletRebuildCount() - rebuildsBefore;
  // With skin=0.4 and dt=0.005, list should be rebuilt far fewer times than
  // once per step
  CHECK(rebuildsDuring < static_cast<size_t>(nSteps));
  CHECK_NOTHROW(simVerlet.validateNeighbourlist(1.0));

  // AUTO mode selects 0.0 at default dt=0.06 and enables skin at fine dt=0.01
  pcd::DPDSimulator simAuto(u, 2, 9, false, "verlet_auto_seed");
  simAuto.setNumOmpThreads(1);
  CHECK(simAuto.getVerletSkin() == Catch::Approx(0.0));
  simAuto.configTimeStep(0.01);
  CHECK(simAuto.getVerletSkin() > 0.0);
  simAuto.refreshCurrentState();
  const size_t autoRebuildsBefore = simAuto.getVerletRebuildCount();
  simAuto.runSimulation(20, false);
  CHECK((simAuto.getVerletRebuildCount() - autoRebuildsBefore) < 20);
}

TEST_CASE("DPD Simulator 3D cell colouring matches single-thread forces and "
          "conserves momentum",
          "[analysis][DPDSimulator][cellcolouring]")
{
  // Boxes covering odd, even, and prime cell counts (nx, ny, nz in 3..9) plus
  // sheared/triclinic geometries
  const std::vector<pe::Box> boxes = {
    pe::Box(0.0, 4.5, 0.0, 6.0, 0.0, 7.5),   // ~3, 4, 5 cells at rList=1.4
    pe::Box(0.0, 8.6, 0.0, 10.0, 0.0, 11.4), // ~6, 7, 8 cells
    pe::Box(0.0, 12.8, 0.0, 7.2, 0.0, 9.9),  // ~9, 5, 7 cells
    pe::Box(0.0, 8.0, 0.0, 8.0, 0.0, 8.0)
      .withSimpleShear(0.45, pe::ShearPlane::XY),
    pe::Box(0.0, 8.5, 0.0, 9.2, 0.0, 7.8, 1.5, -1.1, 0.9),
  };

  const size_t boxIdx =
    GENERATE(size_t{ 0 }, size_t{ 1 }, size_t{ 2 }, size_t{ 3 }, size_t{ 4 });
  const double skin = GENERATE(0.0, 0.4);
  CAPTURE(boxIdx, skin);

  const pe::Box& box = boxes[boxIdx];
  const int numAtoms = 450;
  const pe::Universe u = buildDeterministicDPDTestUniverse(box, numAtoms);

  pcd::DPDSimulator sim1(u, 2, 9, false, "color_seed");
  pcd::DPDSimulator sim4(u, 2, 9, false, "color_seed");
  sim1.configA(25.0);
  sim1.configPairA(1, 2, 40.0);
  sim1.configSigma(0.0);
  sim1.configGamma(4.5);
  sim1.configVerletSkin(skin);
  sim1.setNumOmpThreads(1);

  sim4.configA(25.0);
  sim4.configPairA(1, 2, 40.0);
  sim4.configSigma(0.0);
  sim4.configGamma(4.5);
  sim4.configVerletSkin(skin);
#ifdef OPENMP_FOUND
  sim4.setNumOmpThreads(4);
#else
  sim4.setNumOmpThreads(1);
#endif

  Eigen::VectorXd f1 = Eigen::VectorXd::Zero(3 * numAtoms);
  Eigen::VectorXd f4 = Eigen::VectorXd::Zero(3 * numAtoms);
  Eigen::Matrix3d s1 = Eigen::Matrix3d::Zero();
  Eigen::Matrix3d s4 = Eigen::Matrix3d::Zero();
  pcd::DPDPerformanceTimer timer;

  const double p1 = sim1.computeForces(
    f1, s1, sim1.getCoordinates(), sim1.getVelocities(), timer, 0.04, 1.0);
  const double p4 = sim4.computeForces(
    f4, s4, sim4.getCoordinates(), sim4.getVelocities(), timer, 0.04, 1.0);

  CHECK(f1.isApprox(f4, 1e-12));
  CHECK(s1.isApprox(s4, 1e-12));
  CHECK(p1 == Catch::Approx(p4).margin(1e-12));

  // Total force must vanish by Newton's third law
  const Eigen::Vector3d totalF = f4.reshaped(3, numAtoms).rowwise().sum();
  CHECK(totalF.norm() < 1e-10);
}

TEST_CASE("DPD Simulator flat bond layout handles formation, slip-springs, "
          "shifts, relocations, and restart round-trip",
          "[analysis][DPDSimulator][flatbonds]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  std::vector<pe::AtomId> ids;
  std::vector<int> types;
  std::vector<double> xs;
  std::vector<double> ys;
  std::vector<double> zs;
  std::vector<int> zeros;
  for (int c = 0; c < 6; ++c) {
    for (int b = 0; b < 6; ++b) {
      ids.push_back(static_cast<pe::AtomId>(ids.size() + 1));
      types.push_back((b == 0 && c % 2 == 0) ? 2 : 1);
      xs.push_back(1.0 + 0.9 * static_cast<double>(b));
      ys.push_back(1.0 + 1.1 * static_cast<double>(c));
      zs.push_back(2.0 + 0.2 * static_cast<double>(c % 3));
    }
  }
  zeros.assign(ids.size(), 0);
  u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
  std::vector<pe::AtomId> from;
  std::vector<pe::AtomId> to;
  for (int c = 0; c < 6; ++c) {
    const pe::AtomId base = static_cast<pe::AtomId>(c * 6 + 1);
    for (int b = 0; b < 5; ++b) {
      from.push_back(base + static_cast<pe::AtomId>(b));
      to.push_back(base + static_cast<pe::AtomId>(b + 1));
    }
  }
  u.addBonds(from, to);

  pcd::DPDSimulator sim(u, 2, 9, false, "flat_bonds_seed");
  sim.configSlipspringLowCutoff(0.3);
  sim.configSlipspringHighCutoff(2.5);
  sim.configAllowRelocationInNetwork(true);
  REQUIRE_NOTHROW(sim.validateState());

  // Create slip-springs before AND after covalent bond formation
  const int createdInitial = sim.createSlipSprings(12, 9);
  REQUIRE(createdInitial > 0);
  REQUIRE_NOTHROW(sim.validateState());

  // Covalent bond formation shifts slip-spring slot indices in bond arrays
  const std::unordered_map<int, int> maxBonds = { { 1, 2 }, { 2, 4 } };
  sim.configBondFormation(4, maxBonds, 2.0, 1, 2, 1, false);
  sim.attemptBondFormation();
  REQUIRE_NOTHROW(sim.validateState());

  // Exercise both shiftOneAtATime modes and both collapse handling modes
  for (const bool oneAtATime : { false, true }) {
    for (const pcd::SlipSpringCollapseHandling handling :
         { pcd::SlipSpringCollapseHandling::RELOCATE_RANDOMLY,
           pcd::SlipSpringCollapseHandling::REJECT }) {
      sim.configShiftOneAtATime(oneAtATime);
      sim.configSlipSpringCollapseHandling(handling);
      for (int iter = 0; iter < 10; ++iter) {
        REQUIRE_NOTHROW(sim.shiftSlipSprings(1.5));
        REQUIRE_NOTHROW(sim.relocateSlipSprings(1.5));
        REQUIRE_NOTHROW(sim.validateState());
      }
    }
  }

  sim.configNumStepsDPD(5);
  sim.configNumStepsMC(5);
  REQUIRE_NOTHROW(sim.runSimulation(10, true));
  REQUIRE_NOTHROW(sim.validateState());
  REQUIRE_NOTHROW(sim.validateNeighbourlist(1.0));

#ifdef CEREALIZABLE
  const std::string restartPath =
    (std::filesystem::temp_directory_path() / "pylimer_flat_bonds_restart.bin")
      .string();
  std::remove(restartPath.c_str());
  sim.writeRestartFile(restartPath);
  REQUIRE(std::filesystem::exists(restartPath));
  pcd::DPDSimulator loaded = pcd::DPDSimulator::readRestartFile(restartPath);
  std::remove(restartPath.c_str());

  REQUIRE_NOTHROW(loaded.validateState());
  REQUIRE_NOTHROW(loaded.validateNeighbourlist(1.0));
  CHECK(loaded.getVerletSkin() == Catch::Approx(sim.getVerletSkin()));
  CHECK(loaded.getNumBonds() == sim.getNumBonds());
  CHECK(loaded.getNumSlipSprings() == sim.getNumSlipSprings());
  CHECK(loaded.getCoordinates().isApprox(sim.getCoordinates(), 1e-12));
  CHECK(loaded.getBondLengths().isApprox(sim.getBondLengths(), 1e-12));
  REQUIRE_NOTHROW(loaded.runSimulation(5, true));
  REQUIRE_NOTHROW(loaded.validateState());
#endif
}

TEST_CASE("DPD Simulator finds all pairs in thin boxes",
          "[analysis][DPDSimulator][verlet]")
{
  const std::vector<pe::Box> boxes = {
    pe::Box(0.0, 2.5, 0.0, 12.0, 0.0, 13.0),
    pe::Box(0.0, 14.0, 0.0, 2.9, 0.0, 9.0),
    pe::Box(0.0, 2.5, 0.0, 2.5, 0.0, 30.0),
    pe::Box(0.0, 2.4, 0.0, 2.4, 0.0, 2.4),
    pe::Box(0.0, 2.8, 0.0, 9.0, 0.0, 9.0, 0.9, 0.4, -0.7),
  };
  const size_t boxIdx =
    GENERATE(size_t{ 0 }, size_t{ 1 }, size_t{ 2 }, size_t{ 3 }, size_t{ 4 });
  const double skin = GENERATE(0.0, 0.3);
  CAPTURE(boxIdx, skin);
  const pe::Box& box = boxes[boxIdx];
  const int numAtoms = 600;

  pcd::DPDSimulator sim(
    buildDeterministicDPDTestUniverse(box, numAtoms), 2, 9, false, "thin");
#ifdef OPENMP_FOUND
  sim.setNumOmpThreads(GENERATE(1, 4));
#endif
  sim.configA(25.0);
  sim.configSigma(0.0);
  sim.configGamma(4.5);
  sim.configVerletSkin(skin);

  const Eigen::VectorXd coords = sim.getCoordinates();
  const Eigen::VectorXd velocities = Eigen::VectorXd::Zero(coords.size());
  Eigen::VectorXd expected = Eigen::VectorXd::Zero(coords.size());
  for (Eigen::Index i = 0; i < numAtoms; ++i) {
    for (Eigen::Index j = i + 1; j < numAtoms; ++j) {
      Eigen::Vector3d dist =
        coords.segment<3>(3 * i) - coords.segment<3>(3 * j);
      box.handlePBC(dist);
      const double r = dist.norm();
      if (r < 1.0) {
        const Eigen::Vector3d force = 25.0 * (1.0 - r) / r * dist;
        expected.segment<3>(3 * i) += force;
        expected.segment<3>(3 * j) -= force;
      }
    }
  }

  Eigen::VectorXd forces = Eigen::VectorXd::Zero(coords.size());
  Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
  pcd::DPDPerformanceTimer timer;
  sim.computeForces(forces, stress, coords, velocities, timer, 0.04, 1.0);
  CHECK(forces.isApprox(expected, 1e-10));

  // NaN coordinates must be rejected, even with a valid cached pair list
  Eigen::VectorXd invalidCoords = coords;
  invalidCoords[4] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(
    sim.computeForces(
      forces, stress, invalidCoords, velocities, timer, 0.04, 1.0),
    std::invalid_argument);
}

#ifdef CEREALIZABLE
TEST_CASE("DPD Simulator restart files written during a run are current",
          "[analysis][DPDSimulator][verlet]")
{
  const pe::Box box(0.0, 8.0, 0.0, 8.0, 0.0, 8.0);
  pcd::DPDSimulator sim(
    buildDeterministicDPDTestUniverse(box, 600), 2, 9, false, "mid_run");
  sim.configTimeStep(0.005);
  sim.configVerletSkin(1.0);
  const std::string restartPath =
    (std::filesystem::temp_directory_path() / "pylimer_mid_run_restart.bin")
      .string();
  std::remove(restartPath.c_str());
  sim.configRestartOutput(restartPath, 15);
  sim.runSimulation(20, false);
  REQUIRE(std::filesystem::exists(restartPath));
  const pcd::DPDSimulator loaded =
    pcd::DPDSimulator::readRestartFile(restartPath);
  std::remove(restartPath.c_str());
  CHECK_NOTHROW(loaded.validateState());
  CHECK_NOTHROW(loaded.validateNeighbourlist(1.0));
}
#endif

namespace {
/**
 * @brief Parallel strands of beads, crossing the periodic boundaries
 */
pe::Universe
buildStrandsTestUniverse(const int numStrands, const int numBeads)
{
  const pe::Box box(0.0, 8.3, 0.0, 8.3, 0.0, 8.3);
  std::mt19937 rng(4711);
  std::normal_distribution<double> stepDist(0.0, 0.5);
  std::uniform_real_distribution<double> uniform(0.0, 8.3);
  std::vector<pe::AtomId> ids;
  std::vector<double> xs;
  std::vector<double> ys;
  std::vector<double> zs;
  std::vector<pe::AtomId> from;
  std::vector<pe::AtomId> to;
  for (int c = 0; c < numStrands; ++c) {
    Eigen::Vector3d pos(uniform(rng), uniform(rng), uniform(rng));
    for (int b = 0; b < numBeads; ++b) {
      ids.push_back(static_cast<pe::AtomId>(ids.size() + 1));
      if (b > 0) {
        pos += Eigen::Vector3d(stepDist(rng), stepDist(rng), stepDist(rng));
        from.push_back(ids.back() - 1);
        to.push_back(ids.back());
      }
      xs.push_back(pos[0] - 8.3 * std::floor(pos[0] / 8.3));
      ys.push_back(pos[1] - 8.3 * std::floor(pos[1] / 8.3));
      zs.push_back(pos[2] - 8.3 * std::floor(pos[2] / 8.3));
    }
  }
  const std::vector<int> types(ids.size(), 1);
  const std::vector<int> zeros(ids.size(), 0);
  pe::Universe u(box);
  u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
  u.addBonds(from, to);
  return u;
}

/** The forces and the virial stress in the current state. */
std::pair<Eigen::VectorXd, Eigen::Matrix3d>
evaluateForces(pcd::DPDSimulator& sim)
{
  Eigen::VectorXd forces = Eigen::VectorXd::Zero(sim.getCoordinates().size());
  Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
  pcd::DPDPerformanceTimer timer;
  sim.computeForces(forces,
                    stress,
                    sim.getCoordinates(),
                    sim.getVelocities(),
                    timer,
                    sim.getTimestep());
  return { forces, stress };
}

/** Check that the next step starts with the forces of the current state. Only
 * valid without velocity-dependent and random forces. */
void
checkNextStepUsesCurrentForces(pcd::DPDSimulator& sim,
                               const bool withMC = false)
{
  const double dt = sim.getTimestep();
  const Eigen::VectorXd forces = evaluateForces(sim).first;
  const Eigen::VectorXd expected =
    sim.getCoordinates() + dt * sim.getVelocities() + 0.5 * dt * dt * forces;
  sim.runSimulation(1, withMC);
  CHECK((sim.getCoordinates() - expected).cwiseAbs().maxCoeff() < 1e-10);
}

double
sampleMeanTemperature(pcd::DPDSimulator& sim,
                      const int numSamples,
                      const long int stepsPerSample,
                      const bool withMC)
{
  double meanTemperature = 0.0;
  for (int i = 0; i < numSamples; ++i) {
    sim.runSimulation(stepsPerSample, withMC);
    meanTemperature += sim.getTemperature() / numSamples;
  }
  return meanTemperature;
}

/** Total variation distance between sampled and expected state probabilities,
 * where the states are identified by the length of a slip-spring. */
double
distanceFromBoltzmann(const std::map<long int, double>& energyOfState,
                      const std::map<long int, int>& counts,
                      const int numSamples)
{
  double partition = 0.0;
  for (const auto& [state, energy] : energyOfState) {
    partition += std::exp(-energy);
  }
  double distance = 0.0;
  for (const auto& [state, energy] : energyOfState) {
    const auto it = counts.find(state);
    const double sampled =
      it == counts.end() ? 0.0 : static_cast<double>(it->second) / numSamples;
    distance += 0.5 * std::abs(sampled - std::exp(-energy) / partition);
  }
  return distance;
}

long int
stateOfLength(const double length)
{
  return std::lround(length * 1e7);
}
}

TEST_CASE("DPD Simulator never starts a step with outdated forces",
          "[analysis][DPDSimulator]")
{
  pcd::DPDSimulator sim(
    buildStrandsTestUniverse(20, 10), 2, 9, false, "stale_forces");
  sim.configSigma(0.0);
  sim.runSimulation(3, false);

  SECTION("after parameter changes")
  {
    const std::vector<std::function<void()>> changes = {
      [&]() { sim.configA(60.0); },
      [&]() { sim.configPairA(1, 1, 80.0); },
      [&]() { sim.clearPairA(); },
      [&]() { sim.configSpringConstant(7.0); },
      [&]() { sim.configBondRestLength(0.9); },
      [&]() { sim.configAssumeBoxLargeEnough(true); },
    };
    for (const std::function<void()>& change : changes) {
      change();
      checkNextStepUsesCurrentForces(sim);
    }
  }

  SECTION("after changes of the bonds between runs")
  {
    REQUIRE(sim.createSlipSprings(15) == 15);
    checkNextStepUsesCurrentForces(sim);
    REQUIRE(sim.shiftSlipSprings(1e3) > 0);
    checkNextStepUsesCurrentForces(sim);
    REQUIRE(sim.relocateSlipSprings(1e3) > 0);
    checkNextStepUsesCurrentForces(sim);
    sim.addEdge(0, 57, 3);
    checkNextStepUsesCurrentForces(sim);
  }

  SECTION("after bond formation during a run")
  {
    REQUIRE(sim.createSlipSprings(15) == 15);
    sim.configBondFormation(5, { { 1, 3 } }, 1.5, 1, 1, 1);
    sim.runSimulation(1, false);
    REQUIRE(sim.getNrOfBondsToForm() < 5);
    sim.configBondFormation(0, {});
    checkNextStepUsesCurrentForces(sim);
  }

  SECTION("also not after a restart")
  {
#ifdef CEREALIZABLE
    sim.configA(60.0);
    const std::string path =
      (std::filesystem::temp_directory_path() / "pylimer_stale_restart.bin")
        .string();
    sim.writeRestartFile(path);
    pcd::DPDSimulator loaded = pcd::DPDSimulator::readRestartFile(path);
    std::filesystem::remove(path);
    checkNextStepUsesCurrentForces(loaded);
#endif
  }
}

TEST_CASE("DPD Simulator MC phase exchanges the slip-spring forces",
          "[analysis][DPDSimulator]")
{
  // the first half-kick after an MC phase must use the moved slip-springs
  pcd::DPDSimulator sim(
    buildStrandsTestUniverse(20, 10), 2, 9, false, "mc_forces");
  sim.configSigma(0.0);
  sim.configNumStepsDPD(1000);
  sim.configNumStepsMC(3);
  sim.configVerletSkin(0.0);
  REQUIRE(sim.createSlipSprings(20) == 20);

  sim.refreshCurrentState();

  // reproduce the moves of the MC phase on a copy with the same RNG state
  const double kbT = sim.getTargetKbT();
  pcd::DPDSimulator reference(sim);
  reference.relocateSlipSprings(kbT);
  for (int i = 0; i < 3; ++i) {
    reference.shiftSlipSprings(kbT);
  }
  REQUIRE_FALSE(
    reference.getBondLengths().isApprox(sim.getBondLengths(), 1e-6));
  const double dt = sim.getTimestep();
  const Eigen::VectorXd expected =
    sim.getCoordinates() + 0.5 * dt * dt * evaluateForces(reference).first;
  sim.runSimulation(1, true);
  CHECK((sim.getCoordinates() - expected).cwiseAbs().maxCoeff() < 1e-10);
}

TEST_CASE("DPD Simulator keeps the temperature if the bonds change every step",
          "[analysis][DPDSimulator]")
{
  // drawing new random forces at every change would halve the noise
  pcd::DPDSimulator sim(
    buildStrandsTestUniverse(150, 10), 2, 9, false, "mc_every_step");
  sim.configTimeStep(0.04);
  sim.configNumStepsDPD(1);
  sim.configNumStepsMC(1);
  sim.createSlipSprings(100);
  sim.runSimulation(200, true);
  const double meanTemperature = sampleMeanTemperature(sim, 200, 2, true);
  CHECK_THAT(meanTemperature, Catch::Matchers::WithinAbs(1.0, 0.06));
}

TEST_CASE("DPD Simulator chunked runs and restarts reproduce a single run",
          "[analysis][DPDSimulator]")
{
  const pe::Universe u = buildStrandsTestUniverse(60, 10);
  const auto setup = [](pcd::DPDSimulator& sim) {
#ifdef OPENMP_FOUND
    sim.setNumOmpThreads(2);
#endif
    sim.configA(20.0);
    sim.createSlipSprings(40);
    sim.configNumStepsDPD(7);
    sim.configNumStepsMC(2);
    sim.configBondFormation(20, { { 1, 3 } }, 1.2, 5, 1, 1);
  };
  pcd::DPDSimulator once(u, 2, 9, false, "chunks");
  setup(once);
  once.runSimulation(40, true);

  pcd::DPDSimulator chunked(u, 2, 9, false, "chunks");
  setup(chunked);
  for (int chunk = 0; chunk < 8; ++chunk) {
    // unchanged parameters must not trigger a new evaluation of the forces
    chunked.configTimeStep(chunked.getTimestep());
    chunked.configA(20.0);
    chunked.runSimulation(5, true);
#ifdef CEREALIZABLE
    if (chunk == 3) {
      chunked =
        pcd::DPDSimulator::readRestartString(pu::serializeToString(chunked));
    }
#endif
  }
  CHECK(
    (chunked.getCoordinates() - once.getCoordinates()).cwiseAbs().maxCoeff() ==
    0.0);
  CHECK(chunked.getStressTensor() == once.getStressTensor());
  CHECK_NOTHROW(chunked.validateState());
}

TEST_CASE("DPD Simulator bond forces do not depend on the number of threads",
          "[analysis][DPDSimulator]")
{
  pe::Universe u = buildStrandsTestUniverse(1000, 10);
  // a parallel bond, and a bond of a bead with itself
  u.addBonds(2, { 1, 5 }, { 2, 5 }, { 1, 1 });
  pcd::DPDSimulator sim(u, 2, 9, false, "bond_threads", GENERATE(false, true));
  sim.configA(0.0);
  sim.configSigma(0.0);
  sim.configBondRestLength(GENERATE(0.0, 0.7));
  sim.createSlipSprings(500);

  // reference: one bond after the other
  const double k = sim.getSpringConstant();
  const pe::EdgeList edges = sim.getUniverse(true).getEdges();
  Eigen::VectorXd expected = Eigen::VectorXd::Zero(sim.getCoordinates().size());
  Eigen::Matrix3d expectedStress = Eigen::Matrix3d::Zero();
  std::set<std::pair<long int, long int>> connected;
  for (size_t b = 0; b < edges.from.size(); ++b) {
    const long int from = static_cast<long int>(edges.from[b]);
    const long int to = static_cast<long int>(edges.to[b]);
    const bool isNew = connected.insert(std::minmax(from, to)).second;
    const bool isSlipSpring = b >= sim.getNumBonds();
    if (isSlipSpring && !isNew) {
      continue;
    }
    const Eigen::Vector3d r = sim.computeBondDistance(static_cast<int>(b));
    const double r0 = isSlipSpring ? 0.0 : sim.getBondRestLength();
    const Eigen::Vector3d force =
      r.norm() > 0.0 ? Eigen::Vector3d(k * (1.0 - r0 / r.norm()) * r)
                     : Eigen::Vector3d::Zero();
    expected.segment<3>(3 * from) += force;
    expected.segment<3>(3 * to) -= force;
    expectedStress -= force * r.transpose() / sim.getVolume();
  }

  const std::pair<Eigen::VectorXd, Eigen::Matrix3d> serial = [&]() {
    sim.setNumOmpThreads(1);
    return evaluateForces(sim);
  }();
  CHECK(serial.first.isApprox(expected, 1e-12));
  CHECK(serial.second.isApprox(expectedStress, 1e-12));
#ifdef OPENMP_FOUND
  sim.setNumOmpThreads(4);
  const std::pair<Eigen::VectorXd, Eigen::Matrix3d> parallel =
    evaluateForces(sim);
  CHECK((parallel.first - serial.first).cwiseAbs().maxCoeff() == 0.0);
  CHECK(parallel.second.isApprox(serial.second, 1e-13));
#endif
}

#ifdef OPENMP_FOUND
TEST_CASE("DPD Simulator does not replay random forces after changing the "
          "number of threads",
          "[analysis][DPDSimulator]")
{
  const pe::Box box(0.0, 8.0, 0.0, 8.0, 0.0, 8.0);
  pcd::DPDSimulator sim(
    buildDeterministicDPDTestUniverse(box, 600), 2, 9, false, "replay");
  const Eigen::VectorXd coords = sim.getCoordinates();
  const Eigen::VectorXd zeros = Eigen::VectorXd::Zero(coords.size());
  const auto evaluate = [&]() {
    Eigen::VectorXd forces = zeros;
    Eigen::Matrix3d stress;
    pcd::DPDPerformanceTimer timer;
    sim.setNumOmpThreads(2);
    sim.computeForces(forces, stress, coords, zeros, timer);
    return forces;
  };
  const Eigen::VectorXd before = evaluate();
  sim.runSimulation(2, false);
  CHECK_FALSE(evaluate().isApprox(before, 1e-3));
}
#endif

TEST_CASE("DPD Simulator slip-spring moves obey detailed balance",
          "[analysis][DPDSimulator]")
{
  const int numSamples = 200000;

  SECTION("Relocation")
  {
    // dimers only: three in a dense cluster, and one farther away, such that
    // the number of possible partners differs between the beads
    pe::Universe u(20.0, 20.0, 20.0);
    const std::vector<double> xs = { 5.0, 5.7, 5.1, 5.9, 4.6, 5.3, 6.9, 8.5 };
    const std::vector<double> ys = { 5.0, 5.2, 5.9, 6.1, 5.5, 4.4, 5.4, 5.1 };
    const std::vector<double> zs = { 5.0, 5.3, 5.1, 4.6, 5.8, 5.5, 5.2, 5.6 };
    const std::vector<int> zeros(8, 0);
    u.addAtoms({ 1, 2, 3, 4, 5, 6, 7, 8 },
               std::vector<int>(8, 1),
               xs,
               ys,
               zs,
               zeros,
               zeros,
               zeros);
    u.addBonds({ 1, 3, 5, 7 }, { 2, 4, 6, 8 });
    u.addBonds(1, { 1 }, { 4 }, { 9 });
    pcd::DPDSimulator sim(u, 2, 9, false, "relocation_balance");
    sim.configSlipspringLowCutoff(0.5);
    sim.configSlipspringHighCutoff(2.0);
    CHECK(sim.getSlipSpringRelocationAcceptance() ==
          pcd::SlipSpringRelocationAcceptance::METROPOLIS_HASTINGS);

    std::map<long int, double> energyOfState;
    for (size_t i = 0; i < 8; ++i) {
      for (size_t j = i + 1; j < 8; ++j) {
        const double r =
          Eigen::Vector3d(xs[i] - xs[j], ys[i] - ys[j], zs[i] - zs[j]).norm();
        if (r > 0.5 && r <= 2.0) {
          energyOfState[stateOfLength(r)] =
            0.5 * sim.getSpringConstant() * r * r;
        }
      }
    }
    REQUIRE(energyOfState.size() > 10);

    const auto sample = [&]() {
      std::map<long int, int> counts;
      for (int i = 0; i < numSamples; ++i) {
        sim.relocateSlipSprings(1.0);
        counts[stateOfLength(sim.computeBondLength(4))] += 1;
      }
      return distanceFromBoltzmann(energyOfState, counts, numSamples);
    };
    CHECK(sample() < 0.015);

    // the published rule over-represents beads with few partners
    sim.configSlipSpringRelocationAcceptance(
      pcd::SlipSpringRelocationAcceptance::METROPOLIS);
    CHECK(sample() > 0.03);
  }

  SECTION("Shift")
  {
    pe::Universe u(20.0, 20.0, 20.0);
    const std::vector<double> xs = { 5.0, 5.6, 6.3, 5.1, 5.5, 6.0 };
    const std::vector<double> ys = { 5.0, 5.2, 5.1, 5.9, 5.7, 5.8 };
    const std::vector<double> zs = { 5.0, 5.3, 5.1, 5.2, 5.6, 5.9 };
    const std::vector<int> zeros(6, 0);
    u.addAtoms({ 1, 2, 3, 4, 5, 6 },
               std::vector<int>(6, 1),
               xs,
               ys,
               zs,
               zeros,
               zeros,
               zeros);
    u.addBonds({ 1, 2, 4, 5 }, { 2, 3, 5, 6 });
    u.addBonds(1, { 1 }, { 4 }, { 9 });
    pcd::DPDSimulator sim(u, 2, 9, false, "shift_balance");
    const bool oneAtATime = GENERATE(true, false);
    const bool possibilityEmpty = GENERATE(true, false);
    sim.configShiftOneAtATime(oneAtATime);
    sim.configShiftPossibilityEmpty(possibilityEmpty);

    std::map<long int, double> energyOfState;
    for (size_t i = 0; i < 3; ++i) {
      for (size_t j = 3; j < 6; ++j) {
        // moving both ends at once conserves the parity of the sum of indices
        if (!oneAtATime && (i + j) % 2 == 0) {
          continue;
        }
        const double r =
          Eigen::Vector3d(xs[i] - xs[j], ys[i] - ys[j], zs[i] - zs[j]).norm();
        energyOfState[stateOfLength(r)] = 0.5 * sim.getSpringConstant() * r * r;
      }
    }
    REQUIRE(energyOfState.size() == (oneAtATime ? 9 : 5));
    std::map<long int, int> counts;
    for (int i = 0; i < numSamples; ++i) {
      sim.shiftSlipSprings(1.0);
      counts[stateOfLength(sim.computeBondLength(4))] += 1;
    }
    CHECK(distanceFromBoltzmann(energyOfState, counts, numSamples) < 0.015);
  }
}

TEST_CASE("DPD Simulator shifts slip-springs on beads that were crosslinked",
          "[analysis][DPDSimulator]")
{
  // crosslinker (type 2) bead 3 in the middle of a strand holds a slip-spring,
  // and then gains a third bond
  pe::Universe u(20.0, 20.0, 20.0);
  const std::vector<int> zeros(8, 0);
  u.addAtoms({ 1, 2, 3, 4, 5, 6, 7, 8 },
             { 1, 1, 2, 1, 1, 1, 1, 1 },
             { 1.0, 1.8, 2.6, 3.4, 1.0, 1.8, 2.6, 3.4 },
             { 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0 },
             std::vector<double>(8, 1.0),
             zeros,
             zeros,
             zeros);
  u.addBonds({ 1, 2, 3, 5, 6, 7 }, { 2, 3, 4, 6, 7, 8 });
  u.addBonds(1, { 3 }, { 6 }, { 9 });
  for (int trial = 0; trial < 20; ++trial) {
    pcd::DPDSimulator sim(
      u, 2, 9, false, "crosslinked_slip_" + std::to_string(trial));
    sim.configShiftOneAtATime(true);
    sim.addEdge(2, 7, 3);
    for (int i = 0; i < 10; ++i) {
      REQUIRE_NOTHROW(sim.shiftSlipSprings(100.0));
      REQUIRE_NOTHROW(sim.validateState());
    }
  }
}

TEST_CASE("DPD Simulator keeps the chain ends up to date during curing",
          "[analysis][DPDSimulator]")
{
  pcd::DPDSimulator sim(
    buildStrandsTestUniverse(50, 4), 2, 9, false, "chain_ends");
  REQUIRE(sim.createSlipSprings(30) == 30);
  sim.configBondFormation(60, { { 1, 2 } }, 3.0, 1, 1, 1);
  while (sim.getNrOfBondsToForm() > 20) {
    sim.attemptBondFormation();
    REQUIRE_NOTHROW(sim.validateState());
    REQUIRE_NOTHROW(sim.shiftSlipSprings(1.0));
    REQUIRE_NOTHROW(sim.relocateSlipSprings(1.0));
  }
  CHECK_NOTHROW(sim.validateState());
}

TEST_CASE("DPD Simulator validates its configuration",
          "[analysis][DPDSimulator]")
{
  pcd::DPDSimulator sim(
    buildStrandsTestUniverse(5, 4), 2, 9, false, "validation");
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  for (const double invalid : { nan, inf, -0.1 }) {
    CHECK_THROWS_AS(sim.configLambda(invalid), std::invalid_argument);
    CHECK_THROWS_AS(sim.configSpringConstant(invalid), std::invalid_argument);
  }
  CHECK_THROWS_AS(sim.configLambda(1.1), std::invalid_argument);
  CHECK_THROWS_AS(sim.configRestartOutput("file.bin", -1),
                  std::invalid_argument);
  CHECK_THROWS_AS(sim.configRestartOutput("", 10), std::invalid_argument);
  CHECK_NOTHROW(sim.configRestartOutput("", 0));
  CHECK_THROWS_AS(sim.startMeasuringMSDForAtoms({}), std::invalid_argument);
  CHECK_THROWS_AS(sim.startMeasuringMSDForAtoms({ 1, 4000 }),
                  std::invalid_argument);

  // bond formation can be stopped without repeating the functionalities
  sim.configBondFormation(5, { { 1, 3 } }, 1.0, 1, 1, 1);
  CHECK_THROWS_AS(sim.configBondFormation(5, {}, 1.0, 1, 1, 1),
                  std::invalid_argument);
  CHECK(sim.getNrOfBondsToForm() == 5);
  CHECK_NOTHROW(sim.configBondFormation(0, {}));
  CHECK(sim.getNrOfBondsToForm() == 0);
}

TEST_CASE("DPD Simulator target temperature without thermostat",
          "[analysis][DPDSimulator]")
{
  const pe::Box box(0.0, 5.0, 0.0, 5.0, 0.0, 5.0);
  pcd::DPDSimulator sim(
    buildDeterministicDPDTestUniverse(box, 100), 2, 9, false, "no_thermostat");
  sim.configSigma(0.0);
  // Newtonian dynamics: there is no other temperature than the kinetic one
  CHECK(sim.getTemperature() > 0.0);
  CHECK(sim.getTargetKbT() == sim.getTemperature());
  // friction without noise cools down to zero
  sim.configGamma(4.5);
  CHECK(sim.getTargetKbT() == 0.0);
  // noise without friction heats up without bound
  sim.configSigma(3.0);
  sim.configGamma(0.0);
  CHECK(std::isinf(sim.getTargetKbT()));
}

TEST_CASE("DPD Simulator prints timings only on request",
          "[analysis][DPDSimulator]")
{
  pcd::DPDSimulator sim(buildStrandsTestUniverse(5, 4), 2, 9, false, "timings");
  const auto capturedRun = [&sim]() {
    const std::ostringstream captured;
    std::streambuf* const original = std::cout.rdbuf(captured.rdbuf());
    sim.runSimulation(2, false);
    std::cout.rdbuf(original);
    return captured.str();
  };
  CHECK(capturedRun().empty());
  sim.configPrintTimings(true);
  CHECK(capturedRun().find("Pair-Forces") != std::string::npos);
  sim.configPrintTimings(false);
  CHECK(capturedRun().empty());
}

TEST_CASE("DPD Simulator can return to the automatic Verlet skin",
          "[analysis][DPDSimulator][verlet]")
{
  pcd::DPDSimulator sim(buildStrandsTestUniverse(5, 4), 2, 9, false, "skin");
  sim.configTimeStep(0.01);
  const double automatic = sim.getVerletSkin();
  sim.configVerletSkin(0.0);
  CHECK(sim.getVerletSkinMode() == pcd::VerletSkinMode::FIXED);
  CHECK(sim.getVerletSkin() == 0.0);
  sim.configVerletSkinMode(pcd::VerletSkinMode::AUTO);
  CHECK(sim.getVerletSkin() == automatic);
}

TEST_CASE("DPD Simulator grand-canonical slip-springs follow their equilibrium "
          "distribution",
          "[analysis][DPDSimulator]")
{
  // at fixed positions, the number of slip-springs is Poisson distributed with
  // <Z> = z * (N_a + 2 * sum_{i<j} exp(-U_ij / k_B T)) for N_a admissible beads
  const int numStrands = 4;
  const int numBeads = 4;
  pe::Universe u = buildStrandsTestUniverse(numStrands, numBeads);
  // solvent does not carry slip-springs
  u.addAtoms({ 1001, 1002, 1003 },
             { 1, 1, 1 },
             { 1.0, 4.0, 6.0 },
             { 1.0, 4.0, 6.0 },
             { 1.0, 4.0, 6.0 },
             { 0, 0, 0 },
             { 0, 0, 0 },
             { 0, 0, 0 });
  pcd::DPDSimulator sim(u, 2, 9, false, "grand_canonical");
  const double fugacity = 0.1;
  const double kbT = 1.3;
  sim.configSlipSpringEnsemble(pcd::SlipSpringEnsemble::GRAND_CANONICAL);
  sim.configSlipSpringFugacity(fugacity);
  sim.configSlipspringHighCutoff(3.0);
  // the distribution does not depend on the rate
  sim.configSlipSpringHopProbability(GENERATE(0.06, 0.25));

  const Eigen::Index numAnchors = numStrands * numBeads;
  const Eigen::VectorXd coords = sim.getCoordinates();
  double pairSum = 0.0;
  for (Eigen::Index i = 0; i < numAnchors; ++i) {
    for (Eigen::Index j = i + 1; j < numAnchors; ++j) {
      Eigen::Vector3d r = coords.segment<3>(3 * i) - coords.segment<3>(3 * j);
      u.getBox().handlePBC(r);
      pairSum +=
        std::exp(-0.5 * sim.getSpringConstant() * r.squaredNorm() / kbT);
    }
  }
  const double expectedOnOneBead = fugacity * static_cast<double>(numAnchors);
  const double expectedTotal = expectedOnOneBead + 2.0 * fugacity * pairSum;
  REQUIRE(expectedTotal > 1.5 * expectedOnOneBead);

  sim.runSlipSpringKinetics(500, kbT);
  const int numSamples = 30000;
  double sum = 0.0;
  double sumSquared = 0.0;
  double sumOnOneBead = 0.0;
  for (int i = 0; i < numSamples; ++i) {
    sim.runSlipSpringKinetics(5, kbT);
    const double z = static_cast<double>(sim.getNumSlipSprings());
    sum += z;
    sumSquared += z * z;
    for (size_t s = 0; s < sim.getNumSlipSprings(); ++s) {
      const int bond = static_cast<int>(sim.getNumBonds() + s);
      sumOnOneBead += sim.computeBondLength(bond) == 0.0 ? 1.0 : 0.0;
    }
    if (i % 1000 == 0) {
      REQUIRE_NOTHROW(sim.validateState());
    }
  }
  const double mean = sum / numSamples;
  const double variance = sumSquared / numSamples - mean * mean;
  CHECK_THAT(mean, Catch::Matchers::WithinRel(expectedTotal, 0.04));
  CHECK_THAT(variance, Catch::Matchers::WithinRel(expectedTotal, 0.08));
  CHECK_THAT(sumOnOneBead / numSamples,
             Catch::Matchers::WithinRel(expectedOnOneBead, 0.06));

  // without a supply, all slip-springs vanish
  sim.configSlipSpringFugacity(0.0);
  sim.runSlipSpringKinetics(20000, kbT);
  CHECK(sim.getNumSlipSprings() == 0);
  CHECK_NOTHROW(sim.validateState());
}

TEST_CASE("DPD Simulator runs with grand-canonical slip-springs",
          "[analysis][DPDSimulator]")
{
  pcd::DPDSimulator sim(
    buildStrandsTestUniverse(150, 10), 2, 9, false, "grand_canonical_run");
  sim.configSlipSpringEnsemble(pcd::SlipSpringEnsemble::GRAND_CANONICAL);
  sim.configSlipSpringRedundancyHandling(
    GENERATE(pcd::SlipSpringRedundancyHandling::NO_FORCE,
             pcd::SlipSpringRedundancyHandling::FULL_FORCE));
  sim.configSlipSpringFugacity(0.01);
  sim.configSlipspringHighCutoff(3.0);
  sim.configNumStepsDPD(1);
  sim.configNumStepsMC(1);
  sim.configTimeStep(0.04);
  REQUIRE(sim.getNumSlipSprings() == 0);
  sim.runSimulation(300, true);
  CHECK(sim.getNumSlipSprings() > 20);
  const double meanTemperature = sampleMeanTemperature(sim, 100, 3, true);
  CHECK_NOTHROW(sim.validateState());
  CHECK_THAT(meanTemperature, Catch::Matchers::WithinAbs(1.0, 0.08));

  // back to a fixed number, which removes those with both ends on one bead
  const size_t numSlipSprings = sim.getNumSlipSprings();
  sim.configSlipSpringEnsemble(pcd::SlipSpringEnsemble::CANONICAL);
  sim.runSimulation(5, true);
  CHECK(sim.getNumSlipSprings() == numSlipSprings);
  CHECK(sim.getBondLengths().minCoeff() > 0.0);
  CHECK_NOTHROW(sim.validateState());
}

TEST_CASE("DPD Simulator DPD-VV evaluates the friction at the final velocities",
          "[analysis][DPDSimulator]")
{
  const double dt = GENERATE(0.01, 0.05); // with and without Verlet list
  const int numThreads = GENERATE(1, 3);
  const pe::Universe u = buildStrandsTestUniverse(60, 10);
  pcd::DPDSimulator sim(u, 2, 9, false, "dpd_vv");
  sim.configSigma(0.0);
  sim.configGamma(4.5); // friction, but no noise
  sim.configTimeStep(dt);
#ifdef OPENMP_FOUND
  sim.setNumOmpThreads(numThreads);
#endif
  sim.configIntegrator(pcd::DPDIntegrator::DPD_VV);
  pcd::DPDSimulator evaluator(sim);
  pcd::DPDPerformanceTimer timer;

  Eigen::VectorXd r = sim.getCoordinates();
  Eigen::VectorXd v = sim.getVelocities();
  Eigen::VectorXd f = Eigen::VectorXd::Zero(r.size());
  Eigen::Matrix3d stress;
  evaluator.computeForces(f, stress, r, v, timer, dt);
  const int numSteps = 10;
  for (int i = 0; i < numSteps; ++i) {
    v += 0.5 * dt * f;
    r += dt * v;
    evaluator.computeForces(f, stress, r, v, timer, dt);
    v += 0.5 * dt * f;
    evaluator.computeForces(f, stress, r, v, timer, dt);
  }
  for (Eigen::Index i = 0; i < v.size() / 3; ++i) {
    stress +=
      v.segment<3>(3 * i) * v.segment<3>(3 * i).transpose() / sim.getVolume();
  }

  pcd::DPDSimulator grootWarren(sim);
  grootWarren.configIntegrator(pcd::DPDIntegrator::GROOT_WARREN);
  grootWarren.configLambda(0.5);
  sim.runSimulation(numSteps, false);
  CHECK((sim.getCoordinates() - r).cwiseAbs().maxCoeff() < 1e-10);
  CHECK((sim.getVelocities() - v).cwiseAbs().maxCoeff() < 1e-9);
  CHECK((sim.getStressTensor() - stress).cwiseAbs().maxCoeff() < 1e-9);

  grootWarren.runSimulation(numSteps, false);
  CHECK((grootWarren.getVelocities() - v).cwiseAbs().maxCoeff() > 1e-6);
}

TEST_CASE("DPD Simulator integrators and noise keep the temperature",
          "[analysis][DPDSimulator]")
{
  pcd::DPDSimulator sim(
    buildStrandsTestUniverse(150, 10), 2, 9, false, "integrator_temperature");
  sim.configTimeStep(0.03);
  sim.configLambda(0.5);
  sim.configIntegrator(
    GENERATE(pcd::DPDIntegrator::GROOT_WARREN, pcd::DPDIntegrator::DPD_VV));
  sim.configRandomForceDistribution(
    GENERATE(pcd::RandomForceDistribution::UNIFORM,
             pcd::RandomForceDistribution::GAUSSIAN));
  sim.runSimulation(300, false);
  const double meanTemperature = sampleMeanTemperature(sim, 200, 2, false);
  CHECK_THAT(meanTemperature, Catch::Matchers::WithinAbs(1.015, 0.05));
}

TEST_CASE("DPD Simulator random forces have the configured distribution",
          "[analysis][DPDSimulator]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2 },
             { 1, 1 },
             { 1.0, 1.5 },
             { 1.0, 1.0 },
             { 1.0, 1.0 },
             { 0, 0 },
             { 0, 0 },
             { 0, 0 });
  pcd::DPDSimulator sim(u, 2, 9, false, "noise");
  sim.configA(0.0);
  sim.configSigma(1.0);
  sim.configGamma(0.0);
  sim.configTimeStep(1.0);
  const bool gaussian = GENERATE(false, true);
  sim.configRandomForceDistribution(gaussian
                                      ? pcd::RandomForceDistribution::GAUSSIAN
                                      : pcd::RandomForceDistribution::UNIFORM);
  double m2 = 0.0;
  double m4 = 0.0;
  const int numSamples = 100000;
  for (int i = 0; i < numSamples; ++i) {
    // weight function: 1 - r = 0.5
    const double theta = evaluateForces(sim).first[0] / 0.5;
    m2 += theta * theta / numSamples;
    m4 += std::pow(theta, 4) / numSamples;
  }
  CHECK_THAT(m2, Catch::Matchers::WithinAbs(1.0, 0.03));
  CHECK_THAT(m4 / (m2 * m2),
             Catch::Matchers::WithinAbs(gaussian ? 3.0 : 1.8, 0.12));
}

TEST_CASE("DPD Simulator redundant slip-springs exert forces on request",
          "[analysis][DPDSimulator]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2 },
             { 1, 1 },
             { 1.0, 1.8 },
             { 1.0, 1.0 },
             { 1.0, 1.0 },
             { 0, 0 },
             { 0, 0 },
             { 0, 0 });
  u.addBonds({ 1 }, { 2 });
  u.addBonds(1, { 1 }, { 2 }, { 9 });
  pcd::DPDSimulator sim(u, 2, 9, false, "redundant");
  sim.configA(0.0);
  sim.configSigma(0.0);
  const double bondForce = sim.getSpringConstant() * 0.8;
  CHECK_THAT(evaluateForces(sim).first[0],
             Catch::Matchers::WithinRel(bondForce, 1e-12));
  sim.configSlipSpringRedundancyHandling(
    pcd::SlipSpringRedundancyHandling::FULL_FORCE);
  CHECK_THAT(evaluateForces(sim).first[0],
             Catch::Matchers::WithinRel(2.0 * bondForce, 1e-12));
  CHECK_NOTHROW(sim.validateState());
  checkNextStepUsesCurrentForces(sim);
  sim.configSlipSpringRedundancyHandling(
    pcd::SlipSpringRedundancyHandling::NO_FORCE);
  CHECK_NOTHROW(sim.validateState());
  checkNextStepUsesCurrentForces(sim);
}

TEST_CASE("DPD Simulator keeps slip-springs off the crosslinked beads",
          "[analysis][DPDSimulator]")
{
  // chain ends linked to other chains have two bonds only, i.e., slip-springs
  // would otherwise sit on them, and pass to the other chain
  const int numBeads = 10;
  const pe::Universe u = buildStrandsTestUniverse(100, numBeads);
  const auto countChainChanges =
    [&](const pcd::SlipSpringCrosslinkHandling handling) {
      pcd::DPDSimulator sim(u, 99, 9, false, "crosslinked_beads");
      sim.configSlipSpringCollapseHandling(
        pcd::SlipSpringCollapseHandling::REJECT);
      sim.configSlipSpringCrosslinkHandling(handling);
      REQUIRE(sim.createSlipSprings(100) == 100);
      const pe::EdgeList before = sim.getUniverse(true).getEdges();
      const size_t firstBefore = sim.getNumBonds();
      sim.configBondFormation(120, { { 1, 3 } }, 1.5, 1, 1, 1, false);
      while (sim.getNrOfBondsToForm() > 0) {
        sim.attemptBondFormation();
      }
      REQUIRE_NOTHROW(sim.validateState());
      const pe::EdgeList linked = sim.getUniverse(true).getEdges();
      const size_t firstAfter = sim.getNumBonds();
      std::set<long int> crosslinkedBeads;
      for (size_t b = firstBefore; b < firstAfter; ++b) {
        crosslinkedBeads.insert(static_cast<long int>(linked.from[b]));
        crosslinkedBeads.insert(static_cast<long int>(linked.to[b]));
      }

      const auto endsOf = [&]() {
        const pe::EdgeList edges = sim.getUniverse(true).getEdges();
        std::vector<long int> ends;
        for (size_t s = firstAfter; s < edges.from.size(); ++s) {
          ends.push_back(static_cast<long int>(edges.from[s]));
          ends.push_back(static_cast<long int>(edges.to[s]));
        }
        return ends;
      };
      int numChainChanges = 0;
      int numMovesToCrosslinks = 0;
      const std::vector<long int> initial = endsOf();
      std::vector<long int> previous = initial;
      for (int i = 0; i < 100; ++i) {
        sim.shiftSlipSprings(1.0);
        const std::vector<long int> current = endsOf();
        for (size_t e = 0; e < current.size(); ++e) {
          numChainChanges += current[e] / numBeads != previous[e] / numBeads;
          numMovesToCrosslinks +=
            current[e] != previous[e] && crosslinkedBeads.contains(current[e]);
        }
        previous = current;
      }
      CHECK(previous != initial);
      CHECK_NOTHROW(sim.validateState());
      return std::make_pair(numChainChanges, numMovesToCrosslinks);
    };
  const std::pair<int, int> branchPointsOnly =
    countChainChanges(pcd::SlipSpringCrosslinkHandling::EXCLUDE_BRANCH_POINTS);
  CHECK(branchPointsOnly.second > 0);
  const std::pair<int, int> allCrosslinks = countChainChanges(
    pcd::SlipSpringCrosslinkHandling::EXCLUDE_CROSSLINKED_BEADS);
  CHECK(allCrosslinks.first == 0);
  CHECK(allCrosslinks.second == 0);
}

TEST_CASE("DPD Simulator relocates slip-springs next to formed crosslinks",
          "[analysis][DPDSimulator]")
{
  const pcd::SlipSpringCrosslinkHandling handling =
    GENERATE(pcd::SlipSpringCrosslinkHandling::EXCLUDE_BRANCH_POINTS,
             pcd::SlipSpringCrosslinkHandling::EXCLUDE_CROSSLINKED_BEADS);
  // no bead has the crosslinker type
  pcd::DPDSimulator sim(
    buildStrandsTestUniverse(60, 6), 99, 9, false, "network_relocation");
  sim.configSlipSpringCrosslinkHandling(handling);
  REQUIRE(sim.createSlipSprings(80) == 80);
  sim.configBondFormation(150, { { 1, 3 } }, 2.0, 1, 1, 1);
  for (int i = 0; i < 100 && sim.getNrOfBondsToForm() > 0; ++i) {
    sim.attemptBondFormation();
  }
  sim.configAllowRelocationInNetwork(true);
  CHECK_NOTHROW(sim.validateState());
  CHECK(sim.relocateSlipSprings(10.0) > 0);
  // also up to date for bonds that are formed later
  sim.configBondFormation(10, { { 1, 3 } }, 2.0, 1, 1, 1);
  sim.attemptBondFormation();
  CHECK_NOTHROW(sim.validateState());
}

#ifdef CEREALIZABLE
TEST_CASE("DPD Simulator restarts keep the options of the reference papers",
          "[analysis][DPDSimulator]")
{
  pcd::DPDSimulator sim(
    buildStrandsTestUniverse(40, 8), 99, 9, false, "option_restart");
#ifdef OPENMP_FOUND
  sim.setNumOmpThreads(1);
#endif
  sim.configIntegrator(pcd::DPDIntegrator::DPD_VV);
  sim.configRandomForceDistribution(pcd::RandomForceDistribution::GAUSSIAN);
  sim.configSlipSpringEnsemble(pcd::SlipSpringEnsemble::GRAND_CANONICAL);
  sim.configSlipSpringFugacity(0.02);
  sim.configSlipSpringHopProbability(0.1);
  sim.configSlipSpringRedundancyHandling(
    pcd::SlipSpringRedundancyHandling::FULL_FORCE);
  sim.configSlipSpringCrosslinkHandling(
    pcd::SlipSpringCrosslinkHandling::EXCLUDE_CROSSLINKED_BEADS);
  sim.configBondFormation(20, { { 1, 3 } }, 1.5, 1, 1, 1);
  sim.configNumStepsDPD(2);
  sim.configNumStepsMC(3);
  sim.runSimulation(20, true);
  pcd::DPDSimulator loaded =
    pcd::DPDSimulator::readRestartString(pu::serializeToString(sim));
  CHECK_NOTHROW(loaded.validateState());
  CHECK(loaded.getIntegrator() == sim.getIntegrator());
  CHECK(loaded.getSlipSpringFugacity() == sim.getSlipSpringFugacity());
  sim.runSimulation(20, true);
  loaded.runSimulation(20, true);
  CHECK(loaded.getNumSlipSprings() == sim.getNumSlipSprings());
  CHECK((loaded.getCoordinates() - sim.getCoordinates()).isZero(0.0));
}
#endif

TEST_CASE("DPD Simulator validates the options of the reference papers",
          "[analysis][DPDSimulator]")
{
  pcd::DPDSimulator sim(buildStrandsTestUniverse(5, 4), 2, 9, false, "options");
  for (const double invalid :
       { std::numeric_limits<double>::quiet_NaN(), -0.1 }) {
    CHECK_THROWS_AS(sim.configSlipSpringFugacity(invalid),
                    std::invalid_argument);
    CHECK_THROWS_AS(sim.configSlipSpringHopProbability(invalid),
                    std::invalid_argument);
  }
  CHECK_THROWS_AS(sim.configSlipSpringHopProbability(0.0),
                  std::invalid_argument);
  CHECK_THROWS_AS(sim.configSlipSpringHopProbability(0.3),
                  std::invalid_argument);
  CHECK_THROWS_AS(sim.runSlipSpringKinetics(-1), std::invalid_argument);
  CHECK_THROWS_AS(sim.runSlipSpringKinetics(1, -1.0), std::invalid_argument);
}
