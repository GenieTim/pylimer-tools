#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/utils/StringUtils.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <string>

namespace pe = pylimer_tools::entities;
namespace pu = pylimer_tools::utils;

TEST_CASE("CsvTokenizer works", "[utils][StringUtil]")
{
  pu::CsvTokenizer tk1 = pu::CsvTokenizer("test, test2");
  REQUIRE(tk1.getLength() == 2);
  REQUIRE(tk1.get<std::string>(1) == "test2");
  pu::CsvTokenizer tk2 = pu::CsvTokenizer("test 12  0.001", 3);
  REQUIRE(tk2.getLength() == 3);
  REQUIRE(tk2.get<std::string>(0) == "test");
  REQUIRE(tk2.get<unsigned int>(1) == 12);
  REQUIRE(tk2.get<int>(1) == 12);
  REQUIRE(tk2.get<unsigned long int>(1) == 12);
  REQUIRE(tk2.get<long int>(1) == 12);
  REQUIRE(tk2.get<float>(2) == 0.001f);
  REQUIRE(tk2.get<double>(2) == static_cast<double>(0.001));
  REQUIRE_THAT(tk2.get<long double>(2),
               Catch::Matchers::WithinRel(0.001, 1e-6));

  std::vector<std::string> split;
  split.reserve(2);
  int nSplit = pu::split(split, "test, test2", ", ");
  REQUIRE(nSplit == 2);
  CHECK(split[1] == "test2");
  // tokens of previous calls are dropped
  CHECK(pu::split(split, "single", ", ") == 1);
  CHECK(split == std::vector<std::string>{ "single" });
  CHECK_THROWS_AS(pu::split(split, "test", ""), std::invalid_argument);
  nSplit = pu::split(split, "test\ttest2", "\t");
  REQUIRE(nSplit == 2);

  // empty tokens are dropped, except for the last one
  using Tokens = std::vector<std::string>;
  CHECK(pu::split(split, "a,,b", ",") == 2);
  CHECK(split == Tokens{ "a", "b" });
  CHECK(pu::split(split, ",a,", ",") == 2);
  CHECK(split == Tokens{ "a", "" });
  CHECK(pu::split(split, "", ",") == 1);
  CHECK(split == Tokens{ "" });
  CHECK(pu::split(split, "a, b,c, d", ", ") == 3);
  CHECK(split == Tokens{ "a", "b,c", "d" });

  // Empty and whitespace-only strings do not throw on construction
  const pu::CsvTokenizer emptyTk("");
  CHECK(emptyTk.getLength() == 0);
  CHECK_THROWS_AS(emptyTk.get<std::string>(0), std::runtime_error);
  const pu::CsvTokenizer wsTk("   \t\r\n  ");
  CHECK(wsTk.getLength() == 0);

  // parseNumericToken boundary, sign, scientific notation, overflow, and
  // string_view overload
  {
    const char* p = " 42 -3.5e1 # comment";
    int iVal = 0;
    double dVal = 0.0;
    REQUIRE(pu::parseNumericToken(p, iVal));
    CHECK(iVal == 42);
    REQUIRE(pu::parseNumericToken(p, dVal));
    CHECK_THAT(dVal, Catch::Matchers::WithinRel(-35.0, 1e-6));

    // Leading '+' support and boundary cases
    const char* plusStr = " +42 +0.5 +.25 +1.5e+2 +7";
    int plusInt = 0;
    double plusD1 = 0.0;
    double plusD2 = 0.0;
    double plusD3 = 0.0;
    unsigned int plusU = 0;
    REQUIRE(pu::parseNumericToken(plusStr, plusInt));
    CHECK(plusInt == 42);
    REQUIRE(pu::parseNumericToken(plusStr, plusD1));
    CHECK_THAT(plusD1, Catch::Matchers::WithinRel(0.5, 1e-6));
    REQUIRE(pu::parseNumericToken(plusStr, plusD2));
    CHECK_THAT(plusD2, Catch::Matchers::WithinRel(0.25, 1e-6));
    REQUIRE(pu::parseNumericToken(plusStr, plusD3));
    CHECK_THAT(plusD3, Catch::Matchers::WithinRel(150.0, 1e-6));
    REQUIRE(pu::parseNumericToken(plusStr, plusU));
    CHECK(plusU == 7U);

    // Invalid leading '+' and integer overflow/partial tokens must fail without
    // mutating out
    SECTION("Invalid integer tokens fail without mutating out")
    {
      const auto [token, expectedFail] =
        GENERATE(table<const char*, bool>({ { "+-5", true },
                                            { "++5", true },
                                            { "+ 5", true },
                                            { "+", true },
                                            { "1.5 2", true },
                                            { "12abc", true },
                                            { "999999999999999", true } }));
      CAPTURE(token, expectedFail);
      iVal = 123;
      const char* cursor = token;
      CHECK(pu::parseNumericToken(cursor, iVal) == !expectedFail);
      CHECK(iVal == 123);
    }

    const char* barePlus = "+";
    CHECK_FALSE(pu::parseNumericToken(barePlus, dVal));
    const char* negUnsigned = "-5";
    unsigned int uVal = 99U;
    CHECK_FALSE(pu::parseNumericToken(negUnsigned, uVal));
    CHECK(uVal == 99U);
    const char* hugeDouble = "1e500";
    dVal = 7.0;
    CHECK_FALSE(pu::parseNumericToken(hugeDouble, dVal));
    CHECK(dVal == 7.0);

    // Subnormal underflow flushes cleanly to signed 0.0 instead of failing
    SECTION("Subnormal underflow flushes to signed zero")
    {
      const auto [token, expectNegative] = GENERATE(table<const char*, bool>(
        { { "1e-400", false }, { "-1.25e-350", true } }));
      CAPTURE(token, expectNegative);
      const char* cursor = token;
      dVal = 7.0;
      REQUIRE(pu::parseNumericToken(cursor, dVal));
      CHECK(dVal == 0.0);
      CHECK(std::signbit(dVal) == expectNegative);
    }

    const char* tinyFloat = "1e-50";
    float fVal = 3.0f;
    REQUIRE(pu::parseNumericToken(tinyFloat, fVal));
    CHECK(fVal == 0.0f);

    // Non-finite tokens (nan / inf) are rejected without mutating out
    SECTION("Non-finite tokens are rejected without mutating out")
    {
      const char* badFloat = GENERATE(
        "nan", "-nan", "inf", "+inf", "-inf", "infinity", "0.0001e405");
      CAPTURE(badFloat);
      dVal = 5.5;
      const char* cursor = badFloat;
      CHECK_FALSE(pu::parseNumericToken(cursor, dVal));
      CHECK(dVal == 5.5);
    }

    SECTION("Random integer round-trip through std::to_string and "
            "parseNumericToken")
    {
      const int val = GENERATE(take(10, random(-1000000, 1000000)));
      CAPTURE(val);
      const std::string str = std::to_string(val);
      const char* cursor = str.c_str();
      int parsed = 0;
      REQUIRE(pu::parseNumericToken(cursor, parsed));
      CHECK(parsed == val);
    }

    // CsvTokenizer strict numeric parsing (rejects partial/wrapping tokens)
    const pu::CsvTokenizer strictTk("1.5 12abc -5 1e500 1e-400");
    REQUIRE(strictTk.getLength() == 5);
    CHECK_THROWS_AS(strictTk.get<int>(0), std::runtime_error);
    CHECK_THAT(strictTk.get<double>(0), Catch::Matchers::WithinRel(1.5, 1e-6));
    CHECK_THROWS_AS(strictTk.get<int>(1), std::runtime_error);
    CHECK_THROWS_AS(strictTk.get<unsigned int>(2), std::runtime_error);
    CHECK(strictTk.get<int>(2) == -5);
    CHECK_THROWS_AS(strictTk.get<double>(3), std::runtime_error);
    CHECK(strictTk.get<double>(4) == 0.0);

    // std::string_view overload (does not require NUL termination)
    const std::string backing = "  +12  -2.5e-1 42#commentTRAILING";
    std::string_view sv(backing.data(), backing.size() - 8);
    int svInt1 = 0;
    double svDouble = 0.0;
    int svInt2 = 0;
    REQUIRE(pu::parseNumericToken(sv, svInt1));
    CHECK(svInt1 == 12);
    CHECK(pu::hasRemainingTokens(sv));
    REQUIRE(pu::parseNumericToken(sv, svDouble));
    CHECK_THAT(svDouble, Catch::Matchers::WithinRel(-0.25, 1e-6));
    CHECK(pu::hasRemainingTokens(sv));
    REQUIRE(pu::parseNumericToken(sv, svInt2));
    CHECK(svInt2 == 42);
    CHECK_FALSE(pu::hasRemainingTokens(sv));

    std::string_view emptySv;
    CHECK_FALSE(pu::hasRemainingTokens(emptySv));
    CHECK_FALSE(pu::parseNumericToken(emptySv, svInt1));
  }

  CHECK(pu::trimWhitespaceView(" \t hello \r\n ") == "hello");
  CHECK(pu::trimWhitespaceView(" \t\r\n ").empty());
  const std::vector<std::string_view> wsParts =
    pu::splitWhitespaceView("  a\tb   c\r\n");
  REQUIRE(wsParts.size() == 3);
  CHECK(wsParts[0] == "a");
  CHECK(wsParts[1] == "b");
  CHECK(wsParts[2] == "c");
}

TEST_CASE("parseNumericToken handles floating-point edge cases",
          "[utils][StringUtil]")
{
  SECTION("Accepted tokens, token boundaries and exact rounding")
  {
    const auto [token, expected, consumed] =
      GENERATE(table<const char*, double, int>({
        { "1.", 1.0, 2 },
        { ".5#comment", 0.5, 2 },
        { "-.5 next", -0.5, 3 },
        { "  +2E3\r\n", 2000.0, 6 },
        { "0.1", 0.1, 3 },
        { "1.7976931348623157e308", 1.7976931348623157e308, 22 },
        { "4.9406564584124654e-324", 4.9406564584124654e-324, 23 },
        { "2.2250738585072011e-308", 2.2250738585072011e-308, 23 },
        { "0e999999", 0.0, 8 },
      }));
    CAPTURE(token);
    const char* cursor = token;
    double value = 7.0;
    REQUIRE(pu::parseNumericToken(cursor, value));
    CHECK(value == expected);
    CHECK(cursor - token == consumed);
  }

  SECTION("Rejected tokens leave cursor and value untouched")
  {
    const char* token = GENERATE("0x1A",
                                 "-0X1p3",
                                 "+0x10",
                                 "1.5abc",
                                 "1,5",
                                 "1e",
                                 "1e+",
                                 "1d5",
                                 ".",
                                 "-",
                                 "+-1.0",
                                 "++1.0",
                                 "+ 1.0",
                                 "# 1.0",
                                 "1e400",
                                 "-1e400");
    CAPTURE(token);
    for (const pu::FloatParsePolicy policy :
         { pu::FloatParsePolicy::FINITE_ONLY,
           pu::FloatParsePolicy::ALLOW_NAN }) {
      std::string_view view(token);
      double value = 7.0;
      CHECK_FALSE(pu::parseNumericToken(view, value, policy));
      CHECK(value == 7.0);
      CHECK(view.data() == token);
    }
  }

  SECTION("ALLOW_NAN accepts NaN but not infinity")
  {
    const char* token = GENERATE("nan", "NaN", "-nan", "+nan");
    CAPTURE(token);
    std::string_view view(token);
    double value = 7.0;
    REQUIRE(
      pu::parseNumericToken(view, value, pu::FloatParsePolicy::ALLOW_NAN));
    CHECK(std::isnan(value));
    CHECK(view.empty());

    std::string_view infView("inf");
    value = 7.0;
    CHECK_FALSE(
      pu::parseNumericToken(infView, value, pu::FloatParsePolicy::ALLOW_NAN));
    CHECK(value == 7.0);
  }

  SECTION("float range")
  {
    std::string_view tooLarge("1e39");
    float value = 3.0f;
    CHECK_FALSE(pu::parseNumericToken(tooLarge, value));
    CHECK(value == 3.0f);
    std::string_view negativeTiny("-1e-50");
    REQUIRE(pu::parseNumericToken(negativeTiny, value));
    CHECK(value == 0.0f);
    CHECK(std::signbit(value));
  }

  SECTION("The end of the range bounds the token")
  {
    const std::string backing = "12.5e3";
    std::string_view view(backing.data(), 4);
    double value = 0.0;
    REQUIRE(pu::parseNumericToken(view, value));
    CHECK(value == 12.5);
    CHECK(view.empty());
  }
}

TEST_CASE("appendDoubleGeneral formats like printf %g and round-trips",
          "[utils][StringUtil]")
{
  const double value = GENERATE(0.0,
                                -0.0,
                                1.0,
                                0.1,
                                -1.5,
                                1e-5,
                                1e16,
                                1e300,
                                4.9406564584124654e-324,
                                std::numeric_limits<double>::infinity(),
                                -std::numeric_limits<double>::infinity());
  const int precision = GENERATE(6, 16, 17);
  CAPTURE(value, precision);
  char expected[64];
  std::snprintf(expected, sizeof(expected), "%.*g", precision, value);
  std::string out = "x";
  pu::appendDoubleGeneral(out, value, precision);
  CHECK(out == std::string("x") + expected);
  if (precision == 17 && std::isfinite(value)) {
    std::string_view view = std::string_view(out).substr(1);
    double parsed = 7.0;
    REQUIRE(pu::parseNumericToken(view, parsed));
    CHECK(parsed == value);
    CHECK(std::signbit(parsed) == std::signbit(value));
  }
}

TEST_CASE("String utility functions work", "[utils][StringUtil]")
{
  REQUIRE(pu::to_string("test") == "test");
  REQUIRE(pu::isUpper("TEST"));
  REQUIRE_FALSE(pu::isUpper("TeST"));
  REQUIRE_FALSE(pu::isUpper(""));
  REQUIRE(pu::contains("TEST", "ES"));
  REQUIRE_FALSE(pu::contains("TEST", "es"));
  REQUIRE(pu::trim("  test ") == "test");
  REQUIRE(pu::truncateAtFirst("__test__", "_") == "");
  REQUIRE(pu::truncateAtFirst("test__", "_") == "test");
  REQUIRE(pu::truncateAtFirst("1 2 # a # b", "#") == "1 2 ");
  REQUIRE(pu::truncateAtFirst("test", "_") == "test");
  // REQUIRE(pu::lstrip("__test__", "_") == "test__");
  REQUIRE(pu::startsWith("test", "te"));
  REQUIRE_FALSE(pu::startsWith("test", "es"));
  SECTION("trimLineOmitComment")
  {
    const auto [input, expected] = GENERATE(table<const char*, const char*>(
      { { "  test  ", "test  " },
        { "  ITEM: TIMESTEP # comment\r\n", "ITEM: TIMESTEP " },
        { "  ITEM: TIMESTEP\r\n", "ITEM: TIMESTEP" },
        { "#  test  ", "" } }));
    CAPTURE(input, expected);
    REQUIRE(pu::trimLineOmitComment(std::string(input)) == expected);
    REQUIRE(pu::trimLineOmitComment(input) == expected);
  }
  const std::string vecStr = pu::to_string(Eigen::Vector3d(1.0, 2.0, 3.0));
  CHECK(vecStr.find("1.0") != std::string::npos);
  CHECK(vecStr.find("2.0") != std::string::npos);
  CHECK(vecStr.find("3.0") != std::string::npos);
  CHECK(pu::to_string(std::make_pair(1, 2)) == "(1, 2)");
  CHECK(pu::to_string(std::make_pair(std::string("a"), std::string("b"))) ==
        "(a, b)");
  const std::vector<int> intVec = { 1, 2, 3 };
  CHECK(pu::join(intVec.begin(), intVec.end(), std::string(", ")) == "1, 2, 3");
  const std::vector<std::string> strVec = { "x", "y" };
  CHECK(pu::join(strVec.begin(), strVec.end(), std::string("-")) == "x-y");
  const std::chrono::milliseconds dur =
    std::chrono::hours(1) + std::chrono::minutes(2) + std::chrono::seconds(3) +
    std::chrono::milliseconds(45);
  CHECK(pu::duration_to_string(dur) == "1:02:03.045");
}

TEST_CASE("parseNumericToken handles integer limits and leading characters",
          "[utils][StringUtil]")
{
  SECTION("Limits are parsed exactly, anything beyond is rejected")
  {
    using Limits = std::numeric_limits<int64_t>;
    for (const int64_t expected : { Limits::min(), Limits::max() }) {
      const std::string text = std::to_string(expected);
      std::string_view view(text);
      int64_t value = 7;
      REQUIRE(pu::parseNumericToken(view, value));
      CHECK(value == expected);
      CHECK(view.empty());
    }
    for (const char* const token : { "9223372036854775808",
                                     "-9223372036854775809",
                                     "18446744073709551617",
                                     "55340232221128654849" }) {
      CAPTURE(token);
      std::string_view view(token);
      int64_t value = 7;
      CHECK_FALSE(pu::parseNumericToken(view, value));
      CHECK(value == 7);
    }
    std::string_view beyondInt("2147483648");
    int intValue = 7;
    CHECK_FALSE(pu::parseNumericToken(beyondInt, intValue));
    CHECK(intValue == 7);
  }

  SECTION("Leading whitespace, plus signs and zeros")
  {
    std::string_view view(" \t\r\n\f\v+0012 +.5# comment");
    int intValue = 0;
    double doubleValue = 0.;
    REQUIRE(pu::parseNumericToken(view, intValue));
    CHECK(intValue == 12);
    REQUIRE(pu::parseNumericToken(view, doubleValue));
    CHECK(doubleValue == 0.5);
    CHECK(view == "# comment");
  }

  SECTION("Rejected integers leave the output and the cursor untouched")
  {
    for (const char* const token :
         { "", "  ", "+", "-", "+-1", "++1", "+ 1", "1.0", "1e3", "nan" }) {
      CAPTURE(token);
      std::string_view view(token);
      int value = 7;
      CHECK_FALSE(pu::parseNumericToken(view, value));
      CHECK(value == 7);
      CHECK(view == token);
    }
  }
}
