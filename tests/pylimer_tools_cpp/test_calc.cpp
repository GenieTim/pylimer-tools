#include "../../src/pylimer_tools_cpp/calc/Correlator.h"
#include "../../src/pylimer_tools_cpp/calc/FftCorrelation.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/topo/TopologyCalc.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <random>
#include <stdexcept>
#include <vector>

TEST_CASE("Radius intersection is found", "[TopologyCalc]")
{
  REQUIRE(1 == 2 - 1);
  Eigen::Vector3d center;
  center << 0.0, 0.0, -0.5;

  Eigen::Vector3d queryPoint;
  queryPoint << 0.0, 0.0, 0.5;

  SECTION("Intersection is found")
  {
    Eigen::Vector3d intersectionPoint =
      pylimer_tools::topo::sampleIntersectionPoint(
        center, 1., queryPoint, 1.0, 0.0);
    CHECK_THAT(intersectionPoint[2], Catch::Matchers::WithinAbs(0.0, 1e-12));
  }

  SECTION("Intersection should not be found")
  {
    CHECK_THROWS(pylimer_tools::topo::sampleIntersectionPoint(
      center, 0.1, queryPoint, 0.1, 0.0));
    // Strictly contained non-intersecting spheres
    CHECK_THROWS(pylimer_tools::topo::sampleIntersectionPoint(
      Eigen::Vector3d::Zero(), 5.0, Eigen::Vector3d(0.5, 0.0, 0.0), 1.0, 0.0));
    // Negative radius
    CHECK_THROWS(pylimer_tools::topo::sampleIntersectionPoint(
      center, -1.0, queryPoint, 1.0, 0.0));
    // Concentric spheres with unequal radii
    CHECK_THROWS(pylimer_tools::topo::sampleIntersectionPoint(
      center, 1.0, center, 2.0, 0.0));
  }

  SECTION("Tangent spheres produce finite intersection point")
  {
    const Eigen::Vector3d pt = pylimer_tools::topo::sampleIntersectionPoint(
      Eigen::Vector3d(0.0, 0.0, 0.0),
      1.0,
      Eigen::Vector3d(2.0, 0.0, 0.0),
      1.0,
      1.23);
    CHECK(pt.allFinite());
    CHECK_THAT(pt[0], Catch::Matchers::WithinAbs(1.0, 1e-12));
    CHECK_THAT(pt[1], Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(pt[2], Catch::Matchers::WithinAbs(0.0, 1e-12));
  }

  SECTION("Randomized query distances")
  {
    const double zQuery = GENERATE(0.5, take(5, random(0.1, 1.4)));
    CAPTURE(zQuery);
    const Eigen::Vector3d q(0.0, 0.0, zQuery);
    const Eigen::Vector3d intersectionPoint =
      pylimer_tools::topo::sampleIntersectionPoint(center, 1.0, q, 1.0, 0.0);
    CHECK_THAT((intersectionPoint - center).norm(),
               Catch::Matchers::WithinAbs(1.0, 1e-6));
    CHECK((intersectionPoint - q).norm() <= 1.0 + 1e-6);
  }
}

TEST_CASE("Segment Intersection is found", "[TopologyCalc]")
{
  REQUIRE(1 == 2 - 1);
  const Eigen::Vector3d vertex1(-1.0, -1.0, 0.0);
  const Eigen::Vector3d vertex2(1.0, -1.0, 0.0);
  const Eigen::Vector3d vertex3(1.0, 1.0, 0.0);

  SECTION("Intersection without PBC")
  {
    const auto [ox, oy, oz, tx, ty, tz, shouldIntersect] =
      GENERATE(table<double, double, double, double, double, double, bool>(
        { { 0.5, -0.5, -1.0, 0.5, -0.5, 1.0, true },
          { -0.5, 0.5, -1.0, -0.5, 0.5, 1.0, false },
          { 0.5, -0.5, -1.0, 0.5, -0.5, -2.0, false } }));
    CAPTURE(ox, oy, oz, tx, ty, tz, shouldIntersect);

    const Eigen::Vector3d rayOrigin(ox, oy, oz);
    const Eigen::Vector3d rayTarget(tx, ty, tz);
    Eigen::Vector3d intersectionPoint;

    REQUIRE(
      pylimer_tools::topo::segmentIntersectsTriangle(
        rayOrigin, rayTarget, vertex1, vertex2, vertex3, intersectionPoint) ==
      shouldIntersect);
  }

  SECTION("Intersection found with PBC")
  {
    const Eigen::Vector3d rayOrigin(4.5, 3.5, 3.0);
    const Eigen::Vector3d rayTarget(4.5, 3.5, 5.0);
    Eigen::Vector3d intersectionPoint;

    // In [-2, 2]^3 (L = 4.0), Box::handlePBC uses rint(d / L), so half-box
    // values L/2 = 2.0 (edge1, edge2, direction) remain +2.0 via round-to-even.
    const pylimer_tools::entities::Box box(-2., 2., -2., 2., -2., 2.);
    const std::function<Eigen::Vector3d(Eigen::Vector3d)> pbc =
      [&](Eigen::Vector3d vec) {
        box.handlePBC<Eigen::Vector3d>(vec);
        return vec;
      };

    REQUIRE(pylimer_tools::topo::segmentIntersectsTriangle(
      rayOrigin, rayTarget, vertex1, vertex2, vertex3, intersectionPoint, pbc));
    CHECK_THAT(intersectionPoint[0], Catch::Matchers::WithinAbs(4.5, 1e-12));
    CHECK_THAT(intersectionPoint[1], Catch::Matchers::WithinAbs(3.5, 1e-12));
    CHECK_THAT(intersectionPoint[2], Catch::Matchers::WithinAbs(4.0, 1e-12));
  }

  SECTION("Segment and triangle in different periodic images intersect")
  {
    const pylimer_tools::entities::Box box(-3.0, 3.0, -3.0, 3.0, -3.0, 3.0);
    const std::function<Eigen::Vector3d(Eigen::Vector3d)> pbc =
      [&](Eigen::Vector3d vec) {
        box.handlePBC<Eigen::Vector3d>(vec);
        return vec;
      };

    const Eigen::Vector3d triV0(5.0, -7.0, 12.0);
    const Eigen::Vector3d triV1(7.0, -7.0, 12.0);
    const Eigen::Vector3d triV2(7.0, -5.0, 12.0);
    const Eigen::Vector3d rayOrigin(-5.5, 11.5, -6.8);
    const Eigen::Vector3d rayTarget(-5.5, 11.5, -5.2);
    Eigen::Vector3d intersectionPoint;

    REQUIRE(pylimer_tools::topo::segmentIntersectsTriangle(
      rayOrigin, rayTarget, triV0, triV1, triV2, intersectionPoint, pbc));
    CHECK_THAT(intersectionPoint[0], Catch::Matchers::WithinAbs(-5.5, 1e-12));
    CHECK_THAT(intersectionPoint[1], Catch::Matchers::WithinAbs(11.5, 1e-12));
    CHECK_THAT(intersectionPoint[2], Catch::Matchers::WithinAbs(-6.0, 1e-12));
  }

  SECTION("Triangle straddling a periodic boundary")
  {
    const pylimer_tools::entities::Box box(-3.0, 3.0, -3.0, 3.0, -3.0, 3.0);
    const std::function<Eigen::Vector3d(Eigen::Vector3d)> pbc =
      [&](Eigen::Vector3d vec) {
        box.handlePBC<Eigen::Vector3d>(vec);
        return vec;
      };

    // Triangle spans x in [2.5, 3.0] U [-3.0, -2.5] across the x = +-3.0 face.
    const Eigen::Vector3d triV0(2.5, -0.5, 0.0);
    const Eigen::Vector3d triV1(-2.5, -0.5, 0.0);
    const Eigen::Vector3d triV2(-2.5, 1.0, 0.0);
    Eigen::Vector3d intersectionPoint;

    const Eigen::Vector3d hitOrigin(-2.8, 0.0, -1.0);
    const Eigen::Vector3d hitTarget(-2.8, 0.0, 1.0);
    REQUIRE(pylimer_tools::topo::segmentIntersectsTriangle(
      hitOrigin, hitTarget, triV0, triV1, triV2, intersectionPoint, pbc));
    CHECK_THAT(intersectionPoint[0], Catch::Matchers::WithinAbs(-2.8, 1e-12));
    CHECK_THAT(intersectionPoint[1], Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(intersectionPoint[2], Catch::Matchers::WithinAbs(0.0, 1e-12));

    // A segment at x = 0 would intersect the naive unwrapped triangle, but
    // misses the PBC-wrapped triangle.
    const Eigen::Vector3d missOrigin(0.0, 0.0, -1.0);
    const Eigen::Vector3d missTarget(0.0, 0.0, 1.0);
    REQUIRE_FALSE(pylimer_tools::topo::segmentIntersectsTriangle(
      missOrigin, missTarget, triV0, triV1, triV2, intersectionPoint, pbc));

    // Both triangle (across x = +-3.0) and segment (across z = +-3.0) straddle.
    const Eigen::Vector3d triZ0(2.5, -0.5, -2.9);
    const Eigen::Vector3d triZ1(-2.5, -0.5, -2.9);
    const Eigen::Vector3d triZ2(-2.5, 1.0, -2.9);
    const Eigen::Vector3d straddleOrigin(-2.8, 0.0, 2.2);
    const Eigen::Vector3d straddleTarget(-2.8, 0.0, -2.2);
    REQUIRE(pylimer_tools::topo::segmentIntersectsTriangle(straddleOrigin,
                                                           straddleTarget,
                                                           triZ0,
                                                           triZ1,
                                                           triZ2,
                                                           intersectionPoint,
                                                           pbc));
    CHECK_THAT(intersectionPoint[0], Catch::Matchers::WithinAbs(-2.8, 1e-12));
    CHECK_THAT(intersectionPoint[1], Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(intersectionPoint[2], Catch::Matchers::WithinAbs(3.1, 1e-12));
  }

  SECTION("Non-intersecting PBC cases")
  {
    const pylimer_tools::entities::Box box(-3.0, 3.0, -3.0, 3.0, -3.0, 3.0);
    const std::function<Eigen::Vector3d(Eigen::Vector3d)> pbc =
      [&](Eigen::Vector3d vec) {
        box.handlePBC<Eigen::Vector3d>(vec);
        return vec;
      };
    Eigen::Vector3d intersectionPoint;

    // Periodic image of (-0.5, 0.5, -1.0) -> (-0.5, 0.5, 1.0): outside triangle
    const Eigen::Vector3d outsideOrigin(5.5, 6.5, 5.0);
    const Eigen::Vector3d outsideTarget(5.5, 6.5, 7.0);
    REQUIRE_FALSE(
      pylimer_tools::topo::segmentIntersectsTriangle(outsideOrigin,
                                                     outsideTarget,
                                                     vertex1,
                                                     vertex2,
                                                     vertex3,
                                                     intersectionPoint,
                                                     pbc));

    // Periodic image of (0.5, -0.5, -1.0) -> (0.5, -0.5, -0.5): too short
    const Eigen::Vector3d shortOrigin(6.5, 5.5, 5.0);
    const Eigen::Vector3d shortTarget(6.5, 5.5, 5.5);
    REQUIRE_FALSE(
      pylimer_tools::topo::segmentIntersectsTriangle(shortOrigin,
                                                     shortTarget,
                                                     vertex1,
                                                     vertex2,
                                                     vertex3,
                                                     intersectionPoint,
                                                     pbc));
  }

  SECTION("Degenerate zero-length segment returns false")
  {
    Eigen::Vector3d intersectionPoint;
    const Eigen::Vector3d pointOnPlane(0.5, -0.5, 0.0);
    REQUIRE_FALSE(
      pylimer_tools::topo::segmentIntersectsTriangle(pointOnPlane,
                                                     pointOnPlane,
                                                     vertex1,
                                                     vertex2,
                                                     vertex3,
                                                     intersectionPoint));

    const Eigen::Vector3d nearPoint(0.5, -0.5, 1e-9);
    REQUIRE_FALSE(pylimer_tools::topo::segmentIntersectsTriangle(
      pointOnPlane, nearPoint, vertex1, vertex2, vertex3, intersectionPoint));

    const pylimer_tools::entities::Box box(-3.0, 3.0, -3.0, 3.0, -3.0, 3.0);
    const std::function<Eigen::Vector3d(Eigen::Vector3d)> pbc =
      [&](Eigen::Vector3d vec) {
        box.handlePBC<Eigen::Vector3d>(vec);
        return vec;
      };
    const Eigen::Vector3d imagePoint(6.5, 5.5, 6.0);
    REQUIRE_FALSE(
      pylimer_tools::topo::segmentIntersectsTriangle(pointOnPlane,
                                                     imagePoint,
                                                     vertex1,
                                                     vertex2,
                                                     vertex3,
                                                     intersectionPoint,
                                                     pbc));
  }
}

TEST_CASE("Closed loop Gauss linking number handles topology and degeneracies",
          "[TopologyCalc]")
{
  const std::vector<Eigen::Vector3d> squareXY = {
    Eigen::Vector3d(-1.0, -1.0, 0.0),
    Eigen::Vector3d(1.0, -1.0, 0.0),
    Eigen::Vector3d(1.0, 1.0, 0.0),
    Eigen::Vector3d(-1.0, 1.0, 0.0)
  };

  SECTION("Disjoint unlinked loops give 0")
  {
    const std::vector<Eigen::Vector3d> disjoint = {
      Eigen::Vector3d(5.0, 0.0, -1.0),
      Eigen::Vector3d(7.0, 0.0, -1.0),
      Eigen::Vector3d(7.0, 0.0, 1.0),
      Eigen::Vector3d(5.0, 0.0, 1.0)
    };
    CHECK(pylimer_tools::topo::computeClosedLoopLinkingNumber(squareXY,
                                                              disjoint) == 0);
  }

  SECTION("Hopf link gives +1 and reverses sign under orientation flip")
  {
    const std::vector<Eigen::Vector3d> hopf = { Eigen::Vector3d(0.0, 0.0, -1.0),
                                                Eigen::Vector3d(0.0, 0.0, 1.0),
                                                Eigen::Vector3d(3.0, 0.0, 1.0),
                                                Eigen::Vector3d(
                                                  3.0, 0.0, -1.0) };
    CHECK(pylimer_tools::topo::computeClosedLoopLinkingNumber(squareXY, hopf) ==
          1);
    const std::vector<Eigen::Vector3d> hopfRev(hopf.rbegin(), hopf.rend());
    CHECK(pylimer_tools::topo::computeClosedLoopLinkingNumber(squareXY,
                                                              hopfRev) == -1);
  }

  SECTION("Reverse-wrapped U-poke piercing disk twice in opposite directions "
          "cancels to 0")
  {
    const std::vector<Eigen::Vector3d> uPoke = {
      Eigen::Vector3d(-0.3, 0.2, -1.0),
      Eigen::Vector3d(-0.3, 0.2, 1.0),
      Eigen::Vector3d(0.4, 0.2, 1.0),
      Eigen::Vector3d(0.4, 0.2, -1.0)
    };
    CHECK(pylimer_tools::topo::computeClosedLoopLinkingNumber(squareXY,
                                                              uPoke) == 0);
  }

  SECTION("Double-wound (2,4) torus link gives linking number +-2")
  {
    std::vector<Eigen::Vector3d> wound;
    const int nSegs = 40;
    for (int k = 0; k < nSegs; ++k) {
      const double t = 2.0 * std::numbers::pi * static_cast<double>(k) /
                       static_cast<double>(nSegs);
      // Loops twice around the x-segment (x=0, z=0) while progressing around y
      const double r = 0.6;
      const double x = 1.0 + r * std::cos(2.0 * t);
      const double y = 0.4 * std::sin(t);
      const double z = r * std::sin(2.0 * t);
      wound.emplace_back(x, y, z);
    }
    const int lk =
      pylimer_tools::topo::computeClosedLoopLinkingNumber(squareXY, wound);
    CHECK(std::abs(lk) == 2);
  }

  SECTION("Segment grazing exact centroid or interior fan edge still gives +-1")
  {
    // (0, 0, -1) -> (0, 0, +1) passes right through centroid (0, 0, 0)
    // and (0.5, 0.5, -1) -> (0.5, 0.5, +1) passes right through interior fan
    // edge (0,0,0) -> (1,1,0)
    for (const Eigen::Vector2d& pt :
         { Eigen::Vector2d(0.0, 0.0), Eigen::Vector2d(0.5, 0.5) }) {
      const std::vector<Eigen::Vector3d> grazingHopf = {
        Eigen::Vector3d(pt.x(), pt.y(), -1.0),
        Eigen::Vector3d(pt.x(), pt.y(), 1.0),
        Eigen::Vector3d(3.0, 0.0, 1.0),
        Eigen::Vector3d(3.0, 0.0, -1.0)
      };
      CHECK(std::abs(pylimer_tools::topo::computeClosedLoopLinkingNumber(
              squareXY, grazingHopf)) == 1);
    }
  }
}

TEST_CASE("Correlator validation and edge cases", "[calc][Correlator]")
{
  SECTION("Invalid configuration parameters are rejected")
  {
    const auto [numCorr, p, m] =
      GENERATE(table<int, int, int>({ { 0, 16, 2 },
                                      { 4, 0, 2 },
                                      { 4, 16, 0 },
                                      { 4, 16, 1 },
                                      { 4, 2, 4 },
                                      { 4, 16, 3 },
                                      { 100000, 100000, 2 } }));
    CAPTURE(numCorr, p, m);
    CHECK_THROWS_AS(pylimer_tools::calc::Correlator(numCorr, p, m),
                    std::invalid_argument);
  }

  SECTION("Single-level correlator evaluates finite results")
  {
    pylimer_tools::calc::Correlator corr(1, 4, 1);
    for (int i = 1; i <= 6; ++i) {
      corr.add(static_cast<double>(i));
    }
    const Eigen::VectorXd times = corr.getTimes();
    const Eigen::VectorXd values = corr.getCorrelation();
    CHECK(corr.getNumSamples() == 6);
    CHECK(corr.getNumCorrelators() == 1);
    REQUIRE(times.size() == 4);
    REQUIRE(values.size() == 4);
    for (Eigen::Index i = 0; i < times.size(); ++i) {
      CHECK(std::isfinite(times(i)));
      CHECK(std::isfinite(values(i)));
      CHECK_THAT(times(i),
                 Catch::Matchers::WithinAbs(static_cast<double>(i), 1e-12));
    }

    const Eigen::VectorXd normValues = corr.evaluate(true).correlation;
    REQUIRE(normValues.size() == 4);
    for (Eigen::Index i = 0; i < normValues.size(); ++i) {
      CHECK(std::isfinite(normValues(i)));
    }
  }

  SECTION("setsize resets an already-populated correlator cleanly")
  {
    pylimer_tools::calc::Correlator corr(4, 8, 2);
    for (int i = 0; i < 10; ++i) {
      corr.add(static_cast<double>(i) + 1.0);
    }
    REQUIRE(corr.getNumSamples() == 10);
    REQUIRE(corr.getTimes().size() > 0);

    corr.setsize(2, 4, 2);
    CHECK(corr.getNumSamples() == 0);
    CHECK(corr.getNumCorrelators() == 2);
    CHECK(corr.p == 4);
    CHECK(corr.m == 2);
    CHECK_THAT(corr.accval, Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK(corr.getTimes().size() == 0);
    CHECK(corr.getCorrelation().size() == 0);

    for (int i = 0; i < 4; ++i) {
      corr.add(2.0);
    }
    CHECK(corr.getNumSamples() == 4);
    const Eigen::VectorXd values = corr.getCorrelation();
    REQUIRE(values.size() == 4);
    for (Eigen::Index i = 0; i < values.size(); ++i) {
      CHECK_THAT(values(i), Catch::Matchers::WithinAbs(4.0, 1e-12));
    }
  }

  SECTION("Empty correlator evaluation does not produce NaN")
  {
    pylimer_tools::calc::Correlator corr(4, 8, 2);
    CHECK(corr.getNumSamples() == 0);
    CHECK_THAT(corr.getMean(), Catch::Matchers::WithinAbs(0.0, 1e-12));

    CHECK(corr.getTimes().size() == 0);
    CHECK(corr.getCorrelation().size() == 0);
    CHECK(corr.evaluate(true).times.size() == 0);
  }

  SECTION("Non-finite sample inputs are rejected")
  {
    pylimer_tools::calc::Correlator corr(4, 8, 2);
    const double badVal = GENERATE(std::numeric_limits<double>::quiet_NaN(),
                                   std::numeric_limits<double>::infinity(),
                                   -std::numeric_limits<double>::infinity());
    CAPTURE(badVal);
    CHECK_THROWS_AS(corr.add(badVal), std::invalid_argument);

    Eigen::VectorXd batch(3);
    batch << 1.0, badVal, 2.0;
    CHECK_THROWS_AS(corr.addBatch(batch), std::invalid_argument);
    CHECK(corr.getNumSamples() == 0);
  }

  SECTION("Large negative values are handled accurately without sentinel "
          "collisions")
  {
    pylimer_tools::calc::Correlator corr(2, 4, 2);
    const double val = -5.0e10;
    for (int i = 0; i < 6; ++i) {
      corr.add(val);
    }
    REQUIRE(corr.getNumSamples() == 6);
    REQUIRE(corr.getTimes().size() > 0);
    for (Eigen::Index i = 0; i < corr.getCorrelation().size(); ++i) {
      CHECK_THAT(corr.getCorrelation()(i),
                 Catch::Matchers::WithinRel(val * val, 1e-12));
    }
  }
}

TEST_CASE("Correlator multi-tau evaluation and helper API",
          "[calc][Correlator]")
{
  SECTION("Highest reached correlator level k == kmax is included")
  {
    pylimer_tools::calc::Correlator corr(2, 4, 2);
    const double c = 3.5;
    for (int i = 0; i < 8; ++i) {
      corr.add(c);
    }
    const Eigen::VectorXd times = corr.getTimes();
    const Eigen::VectorXd values = corr.getCorrelation();
    // Level 0: lags 0, 1, 2, 3. Level 1 (k == kmax == 1): lags 2*2=4, 3*2=6.
    REQUIRE(times.size() == 6);
    CHECK_THAT(times(0), Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(times(3), Catch::Matchers::WithinAbs(3.0, 1e-12));
    CHECK_THAT(times(4), Catch::Matchers::WithinAbs(4.0, 1e-12));
    CHECK_THAT(times(5), Catch::Matchers::WithinAbs(6.0, 1e-12));
    for (Eigen::Index i = 0; i < values.size(); ++i) {
      CHECK_THAT(values(i), Catch::Matchers::WithinAbs(c * c, 1e-12));
    }

    const Eigen::VectorXd centered = corr.evaluate(true).correlation;
    for (Eigen::Index i = 0; i < centered.size(); ++i) {
      CHECK_THAT(centered(i), Catch::Matchers::WithinAbs(0.0, 1e-11));
    }
  }

  SECTION("Cosine signal autocorrelation matches analytical 0.5*cos(omega*tau)")
  {
    pylimer_tools::calc::Correlator corr(6, 16, 2);
    const int N = 2048;
    const double omega = GENERATE(0.25, take(5, random(0.15, 0.5)));
    CAPTURE(omega);
    Eigen::VectorXd signal(N);
    for (int i = 0; i < N; ++i) {
      signal(i) = std::cos(omega * static_cast<double>(i));
    }
    corr.addBatch(signal);

    CHECK(corr.getNumSamples() == static_cast<unsigned long int>(N));
    CHECK(corr.getNumCorrelators() == 6);
    CHECK_THAT(corr.getMean(), Catch::Matchers::WithinAbs(0.0, 5e-3));

    const pylimer_tools::calc::Correlator::Result result = corr.evaluate(true);
    const Eigen::VectorXd& times = result.times;
    const Eigen::VectorXd& values = result.correlation;
    REQUIRE(times.size() > 16);
    for (Eigen::Index i = 0; i < 16; ++i) {
      const double expected = 0.5 * std::cos(omega * times(i));
      CHECK_THAT(values(i), Catch::Matchers::WithinAbs(expected, 1e-2));
    }

    corr.reset();
    CHECK(corr.getNumSamples() == 0);
    CHECK(corr.getTimes().size() == 0);
  }

#ifdef CEREALIZABLE
  SECTION("Cereal serialization round-trip preserves Correlator state")
  {
    pylimer_tools::calc::Correlator corr(4, 8, 2);
    for (int i = 0; i < 20; ++i) {
      corr.add(static_cast<double>(i) * 0.5);
    }

    const std::string data = pylimer_tools::utils::serializeToString(corr);
    pylimer_tools::calc::Correlator restored =
      pylimer_tools::calc::Correlator::fromString(data);
    CHECK(restored.getNumSamples() == corr.getNumSamples());
    CHECK(restored.getTimes().isApprox(corr.getTimes()));
    CHECK(restored.getCorrelation().isApprox(corr.getCorrelation()));
  }
#endif
}

TEST_CASE("BatchedCorrelator matches independent Correlators exactly",
          "[calc][BatchedCorrelator]")
{
  SECTION("Validation rejects invalid dimensions and non-finite inputs")
  {
    CHECK_THROWS_AS(pylimer_tools::calc::BatchedCorrelator(0, 4, 8, 2),
                    std::invalid_argument);
    CHECK_THROWS_AS(pylimer_tools::calc::BatchedCorrelator(3, 0, 8, 2),
                    std::invalid_argument);
    CHECK_THROWS_AS(pylimer_tools::calc::BatchedCorrelator(3, 4, 0, 2),
                    std::invalid_argument);
    CHECK_THROWS_AS(pylimer_tools::calc::BatchedCorrelator(3, 4, 8, 0),
                    std::invalid_argument);
    CHECK_THROWS_AS(pylimer_tools::calc::BatchedCorrelator(3, 4, 6, 4),
                    std::invalid_argument);
    CHECK_THROWS_AS(pylimer_tools::calc::BatchedCorrelator(3, 4, 2, 4),
                    std::invalid_argument);

    pylimer_tools::calc::BatchedCorrelator bc(3, 4, 8, 2);
    CHECK_THROWS_AS(bc.add(Eigen::VectorXd::Zero(2)), std::invalid_argument);
    CHECK_THROWS_AS(
      bc.addBatch(pylimer_tools::calc::MatrixXdRowMajor::Zero(4, 2)),
      std::invalid_argument);

    Eigen::VectorXd badVec(3);
    badVec << 1.0, std::numeric_limits<double>::quiet_NaN(), 2.0;
    CHECK_THROWS_AS(bc.add(badVec), std::invalid_argument);

    pylimer_tools::calc::MatrixXdRowMajor badMat =
      pylimer_tools::calc::MatrixXdRowMajor::Ones(2, 3);
    badMat(1, 2) = std::numeric_limits<double>::infinity();
    CHECK_THROWS_AS(bc.addBatch(badMat), std::invalid_argument);
    CHECK(bc.getNumSamples() == 0);
  }

  SECTION("Empty BatchedCorrelator evaluate and evaluateMean")
  {
    pylimer_tools::calc::BatchedCorrelator bc(5, 4, 8, 2);
    CHECK(bc.getNumSignals() == 5);
    CHECK(bc.getNumCorrelators() == 4);
    CHECK(bc.getNumSamples() == 0);
    CHECK(bc.getMeans().size() == 5);
    CHECK(bc.getMeans().isZero());

    const pylimer_tools::calc::BatchedCorrelator::Result r = bc.evaluate(true);
    CHECK(r.times.size() == 0);
    CHECK(r.correlation.rows() == 0);
    CHECK(r.correlation.cols() == 5);

    const pylimer_tools::calc::Correlator::Result rm = bc.evaluateMean(true);
    CHECK(rm.times.size() == 0);
    CHECK(rm.correlation.size() == 0);
  }

  SECTION("Single-step add and addBatch match S independent Correlators")
  {
    constexpr size_t numSignals = 7;
    constexpr unsigned int numCorr = 4;
    constexpr unsigned int p = 8;
    constexpr unsigned int m = 2;
    constexpr Eigen::Index nSteps = 250;

    std::mt19937 rng(12345);
    std::normal_distribution<double> dist(2.5, 1.3);
    pylimer_tools::calc::MatrixXdRowMajor data(nSteps, numSignals);
    for (Eigen::Index t = 0; t < nSteps; ++t) {
      for (size_t s = 0; s < numSignals; ++s) {
        data(t, static_cast<Eigen::Index>(s)) =
          dist(rng) + 0.5 * static_cast<double>(s);
      }
    }

    std::vector<pylimer_tools::calc::Correlator> scalars;
    scalars.reserve(numSignals);
    for (size_t s = 0; s < numSignals; ++s) {
      scalars.emplace_back(numCorr, p, m);
      for (Eigen::Index t = 0; t < nSteps; ++t) {
        scalars[s].add(data(t, static_cast<Eigen::Index>(s)));
      }
    }

    pylimer_tools::calc::BatchedCorrelator batchedStep(
      numSignals, numCorr, p, m);
    for (Eigen::Index t = 0; t < nSteps; ++t) {
      batchedStep.add(data.row(t).transpose());
    }

    pylimer_tools::calc::BatchedCorrelator batchedAll(
      numSignals, numCorr, p, m);
    batchedAll.addBatch(data);

    CHECK(batchedStep.getNumSamples() ==
          static_cast<unsigned long int>(nSteps));
    CHECK(batchedAll.getNumSamples() == static_cast<unsigned long int>(nSteps));

    for (const bool subtractMean : { false, true }) {
      const pylimer_tools::calc::BatchedCorrelator::Result rStep =
        batchedStep.evaluate(subtractMean);
      const pylimer_tools::calc::BatchedCorrelator::Result rAll =
        batchedAll.evaluate(subtractMean);
      const pylimer_tools::calc::Correlator::Result rMean =
        batchedAll.evaluateMean(subtractMean);

      REQUIRE(rStep.times.size() == rAll.times.size());
      REQUIRE(rMean.times.size() == rAll.times.size());
      CHECK(rStep.times.isApprox(rAll.times, 1e-15));
      CHECK(rStep.correlation.isApprox(rAll.correlation, 1e-13));

      Eigen::VectorXd expectedMean = Eigen::VectorXd::Zero(rAll.times.size());
      for (size_t s = 0; s < numSignals; ++s) {
        const pylimer_tools::calc::Correlator::Result rs =
          scalars[s].evaluate(subtractMean);
        REQUIRE(rs.times.size() == rAll.times.size());
        CHECK(rs.times.isApprox(rAll.times, 1e-15));
        CHECK_THAT(batchedAll.getMeans()(static_cast<Eigen::Index>(s)),
                   Catch::Matchers::WithinAbs(scalars[s].getMean(), 1e-12));
        for (Eigen::Index i = 0; i < rs.times.size(); ++i) {
          CHECK_THAT(rAll.correlation(i, static_cast<Eigen::Index>(s)),
                     Catch::Matchers::WithinRel(rs.correlation(i), 1e-12));
          expectedMean(i) +=
            rs.correlation(i) / static_cast<double>(numSignals);
        }
      }
      CHECK(rMean.correlation.isApprox(expectedMean, 1e-12));
    }

    batchedAll.reset();
    CHECK(batchedAll.getNumSamples() == 0);
    CHECK(batchedAll.getTimes().size() == 0);

    batchedAll.setsize(3, 2, 4, 2);
    CHECK(batchedAll.getNumSignals() == 3);
    CHECK(batchedAll.getNumCorrelators() == 2);
    CHECK(batchedAll.p == 4);
    CHECK(batchedAll.m == 2);
  }

  SECTION("Large negative values match without NaN sentinels")
  {
    pylimer_tools::calc::BatchedCorrelator bc(4, 2, 4, 2);
    const double val = -5.0e10;
    const Eigen::VectorXd sample = Eigen::VectorXd::Constant(4, val);
    for (int i = 0; i < 6; ++i) {
      bc.add(sample);
    }
    const pylimer_tools::calc::BatchedCorrelator::Result raw =
      bc.evaluate(false);
    REQUIRE(raw.times.size() > 0);
    for (Eigen::Index r = 0; r < raw.correlation.rows(); ++r) {
      for (Eigen::Index c = 0; c < raw.correlation.cols(); ++c) {
        CHECK_THAT(raw.correlation(r, c),
                   Catch::Matchers::WithinRel(val * val, 1e-12));
      }
    }
    const pylimer_tools::calc::BatchedCorrelator::Result centered =
      bc.evaluate(true);
    CHECK(centered.correlation.norm() < 1e-12 * val * val);
  }

#ifdef CEREALIZABLE
  SECTION("Cereal serialization round-trip preserves BatchedCorrelator and "
          "allows further adds")
  {
    pylimer_tools::calc::BatchedCorrelator bc(4, 3, 8, 2);
    pylimer_tools::calc::MatrixXdRowMajor first(12, 4);
    pylimer_tools::calc::MatrixXdRowMajor second(12, 4);
    for (Eigen::Index t = 0; t < 12; ++t) {
      for (Eigen::Index s = 0; s < 4; ++s) {
        first(t, s) =
          std::sin(0.2 * static_cast<double>(t) + 0.5 * static_cast<double>(s));
        second(t, s) =
          std::cos(0.3 * static_cast<double>(t) - 0.4 * static_cast<double>(s));
      }
    }
    bc.addBatch(first);

    const std::string bytes = pylimer_tools::utils::serializeToString(bc);
    pylimer_tools::calc::BatchedCorrelator restored =
      pylimer_tools::calc::BatchedCorrelator::fromString(bytes);
    CHECK(restored.getNumSignals() == bc.getNumSignals());
    CHECK(restored.getNumSamples() == bc.getNumSamples());
    CHECK(restored.getTimes().isApprox(bc.getTimes()));
    CHECK(restored.getCorrelation().isApprox(bc.getCorrelation()));

    // Verify lazy scratch reallocation after deserialization
    bc.addBatch(second);
    restored.addBatch(second);
    CHECK(restored.getNumSamples() == bc.getNumSamples());
    CHECK(restored.getTimes().isApprox(bc.getTimes(), 1e-15));
    CHECK(restored.getCorrelation().isApprox(bc.getCorrelation(), 1e-13));
  }
#endif
}

TEST_CASE("Exceptions in the parallel power spectrum reach the caller",
          "[calc][FftCorrelation][regression]")
{
  const auto fillBlock = [](const Eigen::Index firstVector,
                            const Eigen::Index /* blockSize */,
                            Eigen::MatrixXd& series) {
    if (firstVector >= 16) {
      throw std::runtime_error("cannot read frame");
    }
    series.setZero();
  };
  CHECK_THROWS_AS(
    pylimer_tools::calc::accumulatePowerSpectrum(8, 160, fillBlock),
    std::runtime_error);
}
