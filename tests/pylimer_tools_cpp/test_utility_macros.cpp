#include "../../src/pylimer_tools_cpp/utils/ParallelExceptionGuard.h"
#include "../../src/pylimer_tools_cpp/utils/PeriodicGridUtils.h"
#include "../../src/pylimer_tools_cpp/utils/utilityMacros.h"

#include <array>
#include <atomic>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace pu = pylimer_tools::utils;

TEST_CASE("Exception macros behave like a single statement",
          "[utilityMacros][header_tests][utils]")
{
  std::ostringstream captured;
  std::streambuf* const oldBuf = std::cerr.rdbuf(captured.rdbuf());

  bool elseReached = false;
  // clang-format off
  if (elseReached)
    INVALIDARG_EXP_IFN(false, "not reached");
  else
    elseReached = true;
  // clang-format on
  const auto throwIf = [](const bool condition) -> void {
    if (condition)
      RUNTIME_EXP("conditional");
  };

  CHECK(elseReached);
  CHECK_NOTHROW(throwIf(false));
  CHECK_THROWS_AS(throwIf(true), std::runtime_error);

  const auto check = [](const int value) -> void {
    INVALIDINDEX_EXP_IFN(APPROX_EQUAL(value, 1, 0.5),
                         "Got " + std::to_string(value) + ".");
  };
  CHECK_NOTHROW(check(1));
  CHECK_THROWS_AS(check(2), std::out_of_range);
  CHECK_THROWS_WITH(check(2),
                    "Got 2.\nFailed condition: APPROX_EQUAL(value, 1, 0.5)");

  std::cerr.rdbuf(oldBuf);
  CHECK(captured.str().empty());
}

TEST_CASE("Closeness macros respect operator precedence",
          "[utilityMacros][header_tests][utils]")
{
  const double x = 1.;
  const double y = 2.;
  CHECK(APPROX_REL_EQUAL(3., x + y, 1e-12));
  CHECK_FALSE(APPROX_REL_EQUAL(-1., x - y - 2., 1e-12));
  CHECK(APPROX_REL_EQUAL(0., 0., 1e-12));
  const bool isTrue = true;
  CHECK(APPROX_EQUAL(isTrue ? 1. : 5., 1., 1e-12));
  CHECK_FALSE(APPROX_EQUAL(1., isTrue ? 2. : 1., 1e-12));
  CHECK(APPROX_WITHIN(1. + 1e-9, 0., isTrue ? 1. : 2., 1e-8));
  CHECK_FALSE(APPROX_WITHIN(1.1, 0., 1., 1e-8));
  CHECK_FALSE(
    APPROX_EQUAL(std::numeric_limits<double>::quiet_NaN(), 1., 1e-12));

  int nrOfEvaluations = 0;
  const auto count = [&nrOfEvaluations]() -> double {
    return static_cast<double>(++nrOfEvaluations);
  };
  CHECK(APPROX_EQUAL(count(), 1., 1e-12));
  CHECK(nrOfEvaluations == 1);

  const bool xorResult = XOR(true, true) == false;
  CHECK(xorResult);
}

TEST_CASE("ParallelExceptionGuard rethrows the first exception",
          "[ParallelExceptionGuard][header_tests][utils]")
{
  SECTION("Sequentially")
  {
    pu::ParallelExceptionGuard guard;
    CHECK_FALSE(guard.hasException());
    CHECK_NOTHROW(guard.rethrowIfException());
    guard.capture(nullptr);
    CHECK_FALSE(guard.hasException());
    guard.run([]() -> void { throw std::runtime_error("first"); });
    guard.run([]() -> void { throw std::logic_error("second"); });
    CHECK(guard.hasException());
    CHECK_THROWS_WITH(guard.rethrowIfException(), "first");
  }

  SECTION("As soon as another thread reports it")
  {
    // without a barrier between the capture and the rethrow
    size_t nrRethrown = 0;
    const size_t nrOfRounds = 200;
    for (size_t round = 0; round < nrOfRounds; ++round) {
      pu::ParallelExceptionGuard guard;
      std::vector<std::thread> threads;
      for (int t = 0; t < 2; ++t) {
        threads.emplace_back([&guard]() -> void {
          guard.run([]() -> void { throw std::runtime_error("thread"); });
        });
      }
      while (!guard.hasException()) {
        std::this_thread::yield();
      }
      try {
        guard.rethrowIfException();
      } catch (const std::runtime_error&) {
        nrRethrown += 1;
      }
      for (std::thread& thread : threads) {
        thread.join();
      }
    }
    CHECK(nrRethrown == nrOfRounds);
  }
}

TEST_CASE("PeriodicGridGeometry cell widths are consistent",
          "[PeriodicGridUtils][header_tests][utils]")
{
  using pylimer_tools::entities::Box;
  const std::array<size_t, 3> dims = { 3, 4, 5 };
  for (const Box& box :
       { Box(10., 11., 12.), Box(0., 10., 0., 11., 0., 12., 4., -3., 5.) }) {
    const pu::PeriodicGridGeometry grid(box, dims);
    CAPTURE(grid.isOrthogonal);
    for (Eigen::Index d = 0; d < 3; ++d) {
      CHECK_THAT(grid.cellWidth[d] * grid.invCellWidth[d],
                 Catch::Matchers::WithinRel(1., 1e-12));
    }
  }
}
