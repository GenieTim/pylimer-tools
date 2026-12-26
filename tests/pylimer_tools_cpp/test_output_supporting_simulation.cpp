#include "../../src/pylimer_tools_cpp/sim/OutputSupportingSimulation.h"
#include "catch_helpers.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace ps = pylimer_tools::sim;

namespace {

class MockOutputSimulation final : public ps::OutputSupportingSimulation
{
public:
  double timestep = 0.01;
  double temperature = 1.0;
  double gamma = 0.0;
  double volume = 100.0;
  double residual = 0.0;
  Eigen::Matrix3d stressTensor = Eigen::Matrix3d::Zero();
  Eigen::VectorXd bondLengths = Eigen::VectorXd::Ones(2);
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(6);
  int numRelocations = 0;
  int numShifts = 0;
  long int numBondsToForm = 0;
  size_t numAtoms = 2;
  size_t numBonds = 1;
  size_t numExtraAtoms = 0;
  size_t numExtraBonds = 0;
  size_t numParticles = 2;
  mutable size_t coordinatesCallCount = 0;

  void exposePrepareAllOutputs() { this->prepareAllOutputs(); }
  void exposeCloseAllOutputs() { this->closeAllOutputs(); }
  void exposeHandleOutput(const long int step) { this->handleOutput(step); }

  bool exposeRequiresDEvaluation(const ps::ComputedDoubleValues val,
                                 const long int step) const
  {
    return this->requiresDEvaluation(val, step);
  }

  bool exposeRequiresIEvaluation(const ps::ComputedIntValues val,
                                 const long int step) const
  {
    return this->requiresIEvaluation(val, step);
  }

  void addMsdOrigin(const Eigen::ArrayXi& indices,
                    const Eigen::VectorXd& origin,
                    const size_t originStep)
  {
    this->msdMeasuredIndices.push_back(indices);
    this->msdOrigins.push_back(origin);
    this->msdOriginTimesteps.push_back(originStep);
  }

#ifdef CEREALIZABLE
  void writeRestartFile(const std::string& /*filename*/) override {}
#endif

  double getCurrentTime(const double currentStep) const override
  {
    return currentStep * this->timestep;
  }
  double getTemperature() const override { return this->temperature; }
  double getGamma() const override { return this->gamma; }
  double getTimestep() const override { return this->timestep; }
  double getVolume() const override { return this->volume; }
  double getResidual() const override { return this->residual; }
  Eigen::Matrix3d getStressTensor() const override
  {
    return this->stressTensor;
  }
  Eigen::VectorXd getBondLengths() const override { return this->bondLengths; }
  Eigen::VectorXd getCoordinates() const override
  {
    this->coordinatesCallCount += 1;
    return this->coordinates;
  }
  long int getNumRelocations() const override { return this->numRelocations; }
  long int getNumShifts() const override { return this->numShifts; }
  long int getNumBondsToForm() const override { return this->numBondsToForm; }
  size_t getNumAtoms() const override { return this->numAtoms; }
  size_t getNumBonds() const override { return this->numBonds; }
  size_t getNumExtraAtoms() const override { return this->numExtraAtoms; }
  size_t getNumExtraBonds() const override { return this->numExtraBonds; }
  size_t getNumParticles() const override { return this->numParticles; }
};

std::vector<std::string>
readLines(const std::string& path)
{
  std::ifstream in(path);
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(in, line)) {
    lines.push_back(line);
  }
  return lines;
}

std::vector<std::string>
splitTab(const std::string& line)
{
  std::vector<std::string> tokens;
  std::istringstream iss(line);
  std::string tok;
  while (std::getline(iss, tok, '\t')) {
    tokens.push_back(tok);
  }
  return tokens;
}

} // namespace

TEST_CASE("OutputSupportingSimulation average output with 0, 1, and 2+ MSD "
          "origins",
          "[analysis][OutputSupportingSimulation]")
{
  const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
  const std::string f0 = (tmpDir / "pylimer_oss_msd0.txt").string();
  const std::string f1 = (tmpDir / "pylimer_oss_msd1.txt").string();
  const std::string f2 = (tmpDir / "pylimer_oss_msd2.txt").string();
  const std::string fLate = (tmpDir / "pylimer_oss_msd_late.txt").string();
  const TempFileGuard cleanup({ f0, f1, f2, fLate });

  SECTION("0 MSD origins with STEP and MSD does not throw or corrupt memory")
  {
    MockOutputSimulation sim;
    ps::OutputConfiguration avgCfg;
    avgCfg.filename = f0;
    avgCfg.useEvery = 1;
    avgCfg.outputEvery = 2;
    avgCfg.intValues = { ps::ComputedIntValues::STEP };
    avgCfg.doubleValues = { ps::ComputedDoubleValues::MSD };

    REQUIRE_NOTHROW(sim.configAverageOutput({ avgCfg }));
    REQUIRE_NOTHROW(sim.exposePrepareAllOutputs());
    REQUIRE_NOTHROW(sim.exposeHandleOutput(1));
    REQUIRE_NOTHROW(sim.exposeHandleOutput(2));
    sim.exposeCloseAllOutputs();

    const std::vector<std::string> lines = readLines(f0);
    REQUIRE(lines.size() == 2);
    CHECK(lines[0] == "OutputStep\tStep");
    const std::vector<std::string> cols = splitTab(lines[1]);
    REQUIRE(cols.size() == 2);
    CHECK(std::stod(cols[0]) == Catch::Approx(2.0));
    CHECK(std::stod(cols[1]) == Catch::Approx(1.5));
  }

  SECTION("1 MSD origin computes exact averaged MSD")
  {
    MockOutputSimulation sim;
    Eigen::ArrayXi idx(3);
    idx << 0, 1, 2;
    sim.addMsdOrigin(idx, Eigen::VectorXd::Zero(3), 0);

    ps::OutputConfiguration avgCfg;
    avgCfg.filename = f1;
    avgCfg.useEvery = 1;
    avgCfg.outputEvery = 2;
    avgCfg.doubleValues = { ps::ComputedDoubleValues::MSD };

    REQUIRE_NOTHROW(sim.configAverageOutput({ avgCfg }));
    REQUIRE_NOTHROW(sim.exposePrepareAllOutputs());

    // Step 1: atom 0 at (1, 0, 0) -> MSD = 1.0
    sim.coordinates << 1.0, 0.0, 0.0, 0.0, 0.0, 0.0;
    sim.exposeHandleOutput(1);
    // Step 2: atom 0 at (2, 0, 0) -> MSD = 4.0; avg = 2.5
    sim.coordinates << 2.0, 0.0, 0.0, 0.0, 0.0, 0.0;
    sim.exposeHandleOutput(2);
    sim.exposeCloseAllOutputs();

    const std::vector<std::string> lines = readLines(f1);
    REQUIRE(lines.size() == 2);
    CHECK(lines[0] == "OutputStep\tMSD0_0");
    const std::vector<std::string> cols = splitTab(lines[1]);
    REQUIRE(cols.size() == 2);
    CHECK(std::stod(cols[1]) == Catch::Approx(2.5));
  }

  SECTION("2+ MSD origins expand columns and hoist getCoordinates()")
  {
    MockOutputSimulation sim;
    Eigen::ArrayXi idx0(3);
    idx0 << 0, 1, 2;
    Eigen::ArrayXi idx1(3);
    idx1 << 3, 4, 5;
    sim.addMsdOrigin(idx0, Eigen::VectorXd::Zero(3), 0);
    sim.addMsdOrigin(idx1, Eigen::VectorXd::Ones(3), 5);

    ps::OutputConfiguration avgCfg;
    avgCfg.filename = f2;
    avgCfg.useEvery = 1;
    avgCfg.outputEvery = 2;
    avgCfg.doubleValues = { ps::ComputedDoubleValues::MSD };

    REQUIRE_NOTHROW(sim.configAverageOutput({ avgCfg }));
    REQUIRE_NOTHROW(sim.exposePrepareAllOutputs());

    // Step 1: idx0 at (1,0,0) -> MSD0=1; idx1 at (1,1,1) -> MSD1=0
    sim.coordinates << 1.0, 0.0, 0.0, 1.0, 1.0, 1.0;
    sim.exposeHandleOutput(1);
    // Step 2: idx0 at (2,0,0) -> MSD0=4; idx1 at (3,1,1) -> MSD1=4
    sim.coordinates << 2.0, 0.0, 0.0, 3.0, 1.0, 1.0;
    sim.exposeHandleOutput(2);
    sim.exposeCloseAllOutputs();

    // getCoordinates() must be hoisted: once per step (2 calls total, not 4)
    CHECK(sim.coordinatesCallCount == 2);

    const std::vector<std::string> lines = readLines(f2);
    REQUIRE(lines.size() == 2);
    CHECK(lines[0] == "OutputStep\tMSD0_0\tMSD1_5");
    const std::vector<std::string> cols = splitTab(lines[1]);
    REQUIRE(cols.size() == 3);
    CHECK(std::stod(cols[1]) == Catch::Approx(2.5));
    CHECK(std::stod(cols[2]) == Catch::Approx(2.0));
  }

  SECTION("Adding MSD origin after configAverageOutput resizes safely")
  {
    MockOutputSimulation sim;
    ps::OutputConfiguration avgCfg;
    avgCfg.filename = fLate;
    avgCfg.useEvery = 1;
    avgCfg.outputEvery = 2;
    avgCfg.doubleValues = { ps::ComputedDoubleValues::MSD };

    REQUIRE_NOTHROW(sim.configAverageOutput({ avgCfg }));

    Eigen::ArrayXi idx0(3);
    idx0 << 0, 1, 2;
    Eigen::ArrayXi idx1(3);
    idx1 << 3, 4, 5;
    sim.addMsdOrigin(idx0, Eigen::VectorXd::Zero(3), 0);
    sim.addMsdOrigin(idx1, Eigen::VectorXd::Zero(3), 0);

    REQUIRE_NOTHROW(sim.exposePrepareAllOutputs());
    sim.coordinates << 1.0, 0.0, 0.0, 0.0, 2.0, 0.0;
    REQUIRE_NOTHROW(sim.exposeHandleOutput(1));
    REQUIRE_NOTHROW(sim.exposeHandleOutput(2));
    sim.exposeCloseAllOutputs();

    const std::vector<std::string> lines = readLines(fLate);
    REQUIRE(lines.size() == 2);
    CHECK(lines[0] == "OutputStep\tMSD0_0\tMSD1_0");
    const std::vector<std::string> cols = splitTab(lines[1]);
    REQUIRE(cols.size() == 3);
    CHECK(std::stod(cols[1]) == Catch::Approx(1.0));
    CHECK(std::stod(cols[2]) == Catch::Approx(4.0));
  }
}

TEST_CASE(
  "OutputSupportingSimulation multiple average configs with useEvery > 1 "
  "do not overwrite each other",
  "[analysis][OutputSupportingSimulation]")
{
  const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
  const std::string f1 = (tmpDir / "pylimer_oss_avg_u2.txt").string();
  const std::string f2 = (tmpDir / "pylimer_oss_avg_u3.txt").string();
  const TempFileGuard cleanup({ f1, f2 });

  MockOutputSimulation sim;

  ps::OutputConfiguration cfg1;
  cfg1.filename = f1;
  cfg1.useEvery = 2;
  cfg1.outputEvery = 4;
  cfg1.doubleValues = { ps::ComputedDoubleValues::TEMPERATURE };

  ps::OutputConfiguration cfg2;
  cfg2.filename = f2;
  cfg2.useEvery = 3;
  cfg2.outputEvery = 6;
  cfg2.doubleValues = { ps::ComputedDoubleValues::VOLUME };

  REQUIRE_NOTHROW(sim.configAverageOutput({ cfg1, cfg2 }));
  REQUIRE_NOTHROW(sim.exposePrepareAllOutputs());

  for (long int step = 1; step <= 6; ++step) {
    sim.temperature = static_cast<double>(step) * 10.0;
    sim.volume = static_cast<double>(step) * 100.0;
    sim.exposeHandleOutput(step);
  }
  sim.exposeCloseAllOutputs();

  // cfg1 samples at steps 2 (20.0) and 4 (40.0) -> avg = 30.0
  const std::vector<std::string> lines1 = readLines(f1);
  REQUIRE(lines1.size() == 2);
  const std::vector<std::string> cols1 = splitTab(lines1[1]);
  REQUIRE(cols1.size() == 2);
  CHECK(std::stod(cols1[0]) == Catch::Approx(4.0));
  CHECK(std::stod(cols1[1]) == Catch::Approx(30.0));

  // cfg2 samples at steps 3 (300.0) and 6 (600.0) -> avg = 450.0
  const std::vector<std::string> lines2 = readLines(f2);
  REQUIRE(lines2.size() == 2);
  const std::vector<std::string> cols2 = splitTab(lines2[1]);
  REQUIRE(cols2.size() == 2);
  CHECK(std::stod(cols2[0]) == Catch::Approx(6.0));
  CHECK(std::stod(cols2[1]) == Catch::Approx(450.0));
}

TEST_CASE("OutputSupportingSimulation autocorrelation rejects MSD and scales "
          "Step by useEvery",
          "[analysis][OutputSupportingSimulation]")
{
  const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
  const std::string fAc = (tmpDir / "pylimer_oss_ac.txt").string();
  const TempFileGuard cleanup({ fAc });

  MockOutputSimulation sim;

  ps::OutputConfiguration badAc;
  badAc.filename = fAc;
  badAc.useEvery = 2;
  badAc.outputEvery = 4;
  badAc.doubleValues = { ps::ComputedDoubleValues::MSD };
  CHECK_THROWS_AS(sim.configAutoCorrelatorOutput({ badAc }),
                  std::invalid_argument);

  const std::tuple<int, int> acConfig =
    GENERATE(table<int, int>({ { 1, 3 }, { 2, 6 }, { 3, 9 } }));
  const int useEvery = std::get<0>(acConfig);
  const int outputEvery = std::get<1>(acConfig);
  CAPTURE(useEvery, outputEvery);

  ps::OutputConfiguration goodAc;
  goodAc.filename = fAc;
  goodAc.useEvery = useEvery;
  goodAc.outputEvery = outputEvery;
  goodAc.doubleValues = { ps::ComputedDoubleValues::TEMPERATURE };

  REQUIRE_NOTHROW(sim.configAutoCorrelatorOutput({ goodAc }, 4, 8, 2));
  REQUIRE_NOTHROW(sim.exposePrepareAllOutputs());

  for (long int step = 1; step <= outputEvery; ++step) {
    sim.temperature = static_cast<double>(step);
    sim.exposeHandleOutput(step);
  }
  sim.exposeCloseAllOutputs();

  const std::vector<std::string> lines = readLines(fAc);
  std::vector<double> lags;
  for (const std::string& line : lines) {
    if (!line.empty() && line[0] != '#' && line.rfind("Step\t", 0) != 0) {
      const std::vector<std::string> cols = splitTab(line);
      REQUIRE(cols.size() == 2);
      lags.push_back(std::stod(cols[0]));
    }
  }
  // 3 samples at steps useEvery, 2*useEvery, 3*useEvery -> lags: 0, useEvery,
  // 2*useEvery
  REQUIRE(lags.size() == 3);
  CHECK(lags[0] == Catch::Approx(0.0));
  CHECK(lags[1] == Catch::Approx(static_cast<double>(useEvery)));
  CHECK(lags[2] == Catch::Approx(static_cast<double>(2 * useEvery)));
}

TEST_CASE("OutputSupportingSimulation reconfiguring outputs resets required "
          "frequencies",
          "[analysis][OutputSupportingSimulation]")
{
  const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
  const std::string fStep = (tmpDir / "pylimer_oss_reconf.txt").string();
  const TempFileGuard cleanup({ fStep });

  MockOutputSimulation sim;

  ps::OutputConfiguration cfg1;
  cfg1.filename = fStep;
  cfg1.outputEvery = 5;
  cfg1.intValues = { ps::ComputedIntValues::NUM_ATOMS };
  cfg1.doubleValues = { ps::ComputedDoubleValues::TEMPERATURE };
  sim.configStepOutput({ cfg1 });

  CHECK(
    sim.exposeRequiresDEvaluation(ps::ComputedDoubleValues::TEMPERATURE, 5));
  CHECK(sim.exposeRequiresIEvaluation(ps::ComputedIntValues::NUM_ATOMS, 5));
  CHECK_FALSE(
    sim.exposeRequiresDEvaluation(ps::ComputedDoubleValues::VOLUME, 5));

  // Reconfigure without TEMPERATURE and NUM_ATOMS
  ps::OutputConfiguration cfg2;
  cfg2.filename = fStep;
  cfg2.outputEvery = 10;
  cfg2.doubleValues = { ps::ComputedDoubleValues::VOLUME };
  sim.configStepOutput({ cfg2 });

  CHECK_FALSE(
    sim.exposeRequiresDEvaluation(ps::ComputedDoubleValues::TEMPERATURE, 5));
  CHECK_FALSE(
    sim.exposeRequiresDEvaluation(ps::ComputedDoubleValues::TEMPERATURE, 10));
  CHECK_FALSE(
    sim.exposeRequiresIEvaluation(ps::ComputedIntValues::NUM_ATOMS, 5));
  CHECK_FALSE(
    sim.exposeRequiresIEvaluation(ps::ComputedIntValues::NUM_ATOMS, 10));
  CHECK(sim.exposeRequiresDEvaluation(ps::ComputedDoubleValues::VOLUME, 10));
}

TEST_CASE("OutputSupportingSimulation consecutive prepareAllOutputs and append "
          "do not duplicate headers",
          "[analysis][OutputSupportingSimulation]")
{
  const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
  const std::string fStep = (tmpDir / "pylimer_oss_headers.txt").string();
  const TempFileGuard cleanup({ fStep });

  MockOutputSimulation sim;
  ps::OutputConfiguration cfg;
  cfg.filename = fStep;
  cfg.outputEvery = 1;
  cfg.intValues = { ps::ComputedIntValues::STEP };
  cfg.doubleValues = { ps::ComputedDoubleValues::TEMPERATURE };
  sim.configStepOutput({ cfg });

  sim.exposePrepareAllOutputs();
  sim.exposeHandleOutput(1);
  sim.exposeCloseAllOutputs();

  // Second run without reconfiguring
  sim.exposePrepareAllOutputs();
  sim.exposeHandleOutput(2);
  sim.exposeCloseAllOutputs();

  // Reconfigure with append = true on existing non-empty file
  cfg.append = true;
  sim.configStepOutput({ cfg });
  sim.exposePrepareAllOutputs();
  sim.exposeHandleOutput(3);
  sim.exposeCloseAllOutputs();

  const std::vector<std::string> lines = readLines(fStep);
  REQUIRE(lines.size() == 4);
  CHECK(lines[0] == "Step\tTemperature");
  CHECK(splitTab(lines[1])[0] == "1");
  CHECK(splitTab(lines[2])[0] == "2");
  CHECK(splitTab(lines[3])[0] == "3");
}

TEST_CASE("OutputSupportingSimulation preserves high precision for small "
          "doubles",
          "[analysis][OutputSupportingSimulation]")
{
  const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
  const std::string fPrec = (tmpDir / "pylimer_oss_precision.txt").string();
  const TempFileGuard cleanup({ fPrec });

  MockOutputSimulation sim;
  const double smallVal = GENERATE(1.234567890123e-9,
                                   9.876543210987e-12,
                                   1.0e-15,
                                   -4.567890123456e-10,
                                   take(5, random(1e-15, 1e-6)));
  CAPTURE(smallVal);
  sim.residual = smallVal;

  ps::OutputConfiguration cfg;
  cfg.filename = fPrec;
  cfg.outputEvery = 1;
  cfg.doubleValues = { ps::ComputedDoubleValues::RESIDUAL };
  sim.configStepOutput({ cfg });

  sim.exposePrepareAllOutputs();
  sim.exposeHandleOutput(1);
  sim.exposeCloseAllOutputs();

  const std::vector<std::string> lines = readLines(fPrec);
  REQUIRE(lines.size() == 2);
  CHECK(lines[1] != "0.000000");
  const double parsed = std::stod(lines[1]);
  CHECK(parsed == Catch::Approx(smallVal).epsilon(1e-12));
}

TEST_CASE("OutputSupportingSimulation averages a partial window over the "
          "samples it holds",
          "[analysis][OutputSupportingSimulation]")
{
  const std::string avgFile =
    (std::filesystem::temp_directory_path() / "pylimer_oss_partial_window.txt")
      .string();
  const TempFileGuard cleanup({ avgFile });

  MockOutputSimulation sim;
  ps::OutputConfiguration avgCfg;
  avgCfg.filename = avgFile;
  avgCfg.useEvery = 1;
  avgCfg.outputEvery = 10;
  avgCfg.intValues = { ps::ComputedIntValues::STEP };
  REQUIRE_NOTHROW(sim.configAverageOutput({ avgCfg }));

  // configured mid-run: the first window holds steps 4..10 only
  sim.exposePrepareAllOutputs();
  for (long int step = 4; step <= 20; ++step) {
    sim.exposeHandleOutput(step);
  }
  sim.exposeCloseAllOutputs();

  const std::vector<std::string> lines = readLines(avgFile);
  REQUIRE(lines.size() == 3);
  const std::vector<std::string> first = splitTab(lines[1]);
  const std::vector<std::string> second = splitTab(lines[2]);
  REQUIRE(first.size() == 2);
  REQUIRE(second.size() == 2);
  CHECK(first[0] == "10");
  CHECK(std::stod(first[1]) == Catch::Approx(7.0));
  CHECK(second[0] == "20");
  CHECK(std::stod(second[1]) == Catch::Approx(15.5));
}

TEST_CASE("OutputSupportingSimulation writes the expected text",
          "[analysis][OutputSupportingSimulation]")
{
  const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
  const std::string fStep = (tmpDir / "pylimer_oss_text_step.txt").string();
  const std::string fAvg = (tmpDir / "pylimer_oss_text_avg.txt").string();
  const std::string fCorr = (tmpDir / "pylimer_oss_text_corr.txt").string();
  const TempFileGuard cleanup({ fStep, fAvg, fCorr });

  MockOutputSimulation sim;
  sim.residual = 1.0 / 3.0;
  sim.volume = 1e20;
  sim.gamma = -1.5e-7;
  sim.numShifts = -12;

  ps::OutputConfiguration cfg;
  cfg.outputEvery = 2;
  cfg.useEvery = 1;
  cfg.doubleValues = { ps::ComputedDoubleValues::RESIDUAL,
                       ps::ComputedDoubleValues::VOLUME,
                       ps::ComputedDoubleValues::GAMMA };
  cfg.filename = fCorr;
  sim.configAutoCorrelatorOutput({ cfg });
  cfg.intValues = { ps::ComputedIntValues::STEP,
                    ps::ComputedIntValues::NUM_SHIFT };
  cfg.filename = fStep;
  sim.configStepOutput({ cfg });
  cfg.filename = fAvg;
  sim.configAverageOutput({ cfg });

  sim.exposePrepareAllOutputs();
  sim.exposeHandleOutput(1);
  sim.exposeHandleOutput(2);

  sim.residual = std::numeric_limits<double>::infinity();
  CHECK_THROWS_WITH(
    sim.exposeHandleOutput(4),
    Catch::Matchers::StartsWith("Expect output quantities to be finite, found "
                                "inf for property Residual."));
  sim.exposeCloseAllOutputs();

  CHECK(readLines(fStep) ==
        std::vector<std::string>{ "Step\tnumShift\tResidual\tVolume\tGamma",
                                  "2\t-12\t0.333333333333333\t1e+20\t"
                                  "-1.5e-07" });
  CHECK(readLines(fAvg) ==
        std::vector<std::string>{
          "OutputStep\tStep\tnumShift\tResidual\tVolume\tGamma",
          "2\t1.5\t-12\t0.333333333333333\t1e+20\t-1.5e-07" });
  const std::vector<std::string> correlation = readLines(fCorr);
  REQUIRE(correlation.size() >= 3);
  CHECK(correlation[0] == "Step\tResidual\tVolume\tGamma");
  CHECK(correlation[1] == "# TimeStep 2");
  CHECK(correlation[2] == "0\t0.111111111111111\t1e+40\t2.25e-14");
}
