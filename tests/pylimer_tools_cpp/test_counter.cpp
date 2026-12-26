#include "../../src/pylimer_tools_cpp/utils/Counter.h"
#include "../../src/pylimer_tools_cpp/utils/PerformanceTimer.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <chrono>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>

namespace pu = pylimer_tools::utils;

TEST_CASE("Counter counts", "[Counter][IndexCounter][header_tests][utils]")
{
  SECTION("Strings are counted correctly")
  {
    pu::Counter counter = pu::Counter<std::string>(2);
    counter.increment("A");
    counter.increment("B");
    counter.increment("A");

    std::unordered_map<std::string, int> results = counter.asMap();
    REQUIRE(results["A"] == 2);
    REQUIRE(results["B"] == 1);
    CHECK(results["C"] == 0);
  }

  SECTION("Integers are counted correctly")
  {
    pu::IndexCounter counter = pu::IndexCounter(5);
    counter.increment(2);
    counter.increment(3);
    counter.increment(2);
    counter.increment(9);
    std::unordered_map<int, int> results = counter.asMap();
    REQUIRE(results[2] == 2);
    REQUIRE(results[3] == 1);
    REQUIRE(results[4] == 0);
    CHECK(results[9] == 1);
  }

  SECTION("Negative indices are rejected")
  {
    pu::IndexCounter counter = pu::IndexCounter(5);
    counter.increment(2);
    CHECK_THROWS_AS(counter.increment(-1), std::out_of_range);
    CHECK(counter.asMap() == std::unordered_map<int, int>{ { 2, 1 } });
  }
}

TEST_CASE("PerformanceTimer reports standard deviation and validates input",
          "[PerformanceTimer][header_tests][utils]")
{
  SECTION("Out-of-range section registration throws")
  {
    pu::PerformanceTimer<2> timer;
    CHECK_NOTHROW(timer.registerSection(1, "ok"));
    CHECK_THROWS_AS(timer.registerSection(2, "bad"), std::out_of_range);
    CHECK_THROWS_AS(timer.start(2), std::out_of_range);
    CHECK_THROWS_AS(timer.section(2), std::out_of_range);
  }

  SECTION("A single measurement has no deviation")
  {
    pu::PerformanceTimer<1> timer;
    timer.registerSection(0, "sec");
    timer.start(0);
    std::this_thread::sleep_for(std::chrono::milliseconds(5));
    timer.stop();

    std::ostringstream captured;
    std::streambuf* const oldBuf = std::cout.rdbuf(captured.rdbuf());
    timer.output();
    std::cout.rdbuf(oldBuf);

    const std::string out = captured.str();
    const size_t lineStart = out.find("\nsec");
    REQUIRE(lineStart != std::string::npos);
    std::istringstream tokens(out.substr(lineStart));
    std::string name, meanUnit;
    int num = 0;
    double mean = 0.;
    double stdDev = -1.;
    tokens >> name >> num >> mean >> meanUnit >> stdDev;
    CHECK(num == 1);
    CHECK(mean > 0.);
    CHECK(stdDev == 0.);
  }

  SECTION("Std column holds the standard deviation, not the variance")
  {
    pu::PerformanceTimer<2> timer;
    timer.registerSection(0, "sec");
    timer.start(0);
    std::this_thread::sleep_for(std::chrono::milliseconds(10));
    timer.stop();
    timer.start(0);
    std::this_thread::sleep_for(std::chrono::milliseconds(40));
    timer.stop();

    std::ostringstream captured;
    std::streambuf* const oldBuf = std::cout.rdbuf(captured.rdbuf());
    timer.output();
    std::cout.rdbuf(oldBuf);

    std::istringstream lines(captured.str());
    std::string line;
    bool found = false;
    while (std::getline(lines, line)) {
      if (line.rfind("sec", 0) != 0) {
        continue;
      }
      std::istringstream tokens(line);
      std::string name, mean, meanUnit, stdev, stdUnit;
      int num = 0;
      tokens >> name >> num >> mean >> meanUnit >> stdev >> stdUnit;
      CHECK(num == 2);
      // total > 1e3 us, so everything is printed in ms
      CHECK(meanUnit == "[ms]");
      CHECK(stdUnit == "[ms]");
      const double meanVal = std::stod(mean);
      const double stdVal = std::stod(stdev);
      // sample std of {10, 40} ms is ~21 ms; the variance would be ~450 ms^2
      CHECK(stdVal > 0.);
      CHECK(stdVal < 2. * meanVal);
      found = true;
    }
    CHECK(found);
  }

  SECTION("Output without measurements does not print NaN")
  {
    pu::PerformanceTimer<2> timer;
    std::ostringstream captured;
    std::streambuf* const oldBuf = std::cout.rdbuf(captured.rdbuf());
    timer.output();
    std::cout.rdbuf(oldBuf);
    const std::string out = captured.str();
    CHECK(out.find("nan") == std::string::npos);
    CHECK(out.find("NaN") == std::string::npos);
  }

  SECTION("Output leaves the formatting of std::cout alone")
  {
    pu::PerformanceTimer<1> timer;
    timer.start(0);
    timer.stop();
    std::ostringstream captured;
    std::streambuf* const oldBuf = std::cout.rdbuf(captured.rdbuf());
    const char oldFill = std::cout.fill();
    const std::streamsize oldPrecision = std::cout.precision();
    const std::ios_base::fmtflags oldFlags = std::cout.flags();
    timer.output();
    std::cout.rdbuf(oldBuf);
    CHECK(std::cout.fill() == oldFill);
    CHECK(std::cout.precision() == oldPrecision);
    CHECK(std::cout.flags() == oldFlags);
    CHECK_FALSE(captured.str().empty());
  }
}
