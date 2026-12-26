#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/utils/ExtraEigenTypes.h"
#include "../../src/pylimer_tools_cpp/utils/StringUtils.h"
#include "../../src/pylimer_tools_cpp/utils/VectorUtils.h"
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <filesystem>
#include <limits>
#include <memory>
#include <random>
#include <string>

#include <Eigen/Dense>

namespace pu = pylimer_tools::utils;

TEMPLATE_TEST_CASE("Eigen vector rows can be removed",
                   "[Eigen][header_tests][utils]",
                   Eigen::VectorXi,
                   Eigen::VectorXd,
                   Eigen::ArrayXi)
{
  using Scalar = typename TestType::Scalar;
  TestType testVec(11);
  testVec =
    TestType::LinSpaced(11, static_cast<Scalar>(0), static_cast<Scalar>(10));
  CHECK(testVec[4] == static_cast<Scalar>(4));
  pu::removeRow(testVec, 2);
  CHECK(testVec[4] == static_cast<Scalar>(5));
  CHECK(testVec.size() == 11 - 1);
  pu::removeRow(testVec, 8);
  CHECK(testVec.size() == 11 - 2);
  CHECK(testVec[4] == static_cast<Scalar>(5));
  CHECK_THROWS(pu::removeRow(testVec, 10));

  pu::removeRows(testVec, 0, 2);
  CHECK(testVec.size() == 11 - 2 - 2);

  // the sum of these arguments overflows an unsigned int
  const unsigned int maxUInt = std::numeric_limits<unsigned int>::max();
  CHECK_THROWS_AS(pu::removeRows(testVec, 2, maxUInt), std::out_of_range);
  CHECK_THROWS_AS(pu::removeRows(testVec, maxUInt, 2), std::out_of_range);
  CHECK(testVec.size() == 11 - 2 - 2);
  CHECK(testVec[4] == static_cast<Scalar>(7));
}

TEST_CASE("Vector Rows can be removed", "[Eigen][header_tests][utils]")
{
  SECTION("std::vector")
  {
    std::vector<int> testVec = { 1, 124, 12, 42, 41, 132, 12, 123, 5, 12, 412 };

    SECTION("By value")
    {
      CHECK(testVec.size() == 11);
      CHECK(pu::contains(testVec, 1));
      CHECK(pu::contains(testVec, 12));
      CHECK_FALSE(pu::contains(testVec, -1));
      CHECK_NOTHROW(pu::removeIfContained(testVec, -1));
      CHECK(testVec.size() == 11);
      CHECK_NOTHROW(pu::removeIfContained(testVec, 12));
      CHECK_FALSE(pu::contains(testVec, 12));
      CHECK(pu::contains(testVec, 1));
      CHECK(testVec.size() == 8);
    }

    SECTION("By index")
    {
      CHECK(testVec.size() == 11);

      std::vector<size_t> emptyIndices = {};
      CHECK_NOTHROW(pu::removeRows<int>(testVec, emptyIndices));
      CHECK(testVec.size() == 11);
      std::vector<size_t> testVec2 = { 11, 12, 13, 1, 2, 3, 4, 4,
                                       5,  5,  5,  6, 7, 8, 9, 10 };
      CHECK_THROWS(pu::removeRows(testVec, testVec2));
      std::vector<size_t> testVec3 = { 1, 2, 3, 0, 4, 4, 5, 5, 5, 6, 7, 8, 10 };
      CHECK_NOTHROW(pu::removeRows(testVec, testVec3));
      CHECK(testVec.size() == 1);
      CHECK(testVec[0] == 12);
    }
  }
}

TEST_CASE("First occurrence is found", "[VectorUtils][header_tests][utils]")
{
  const std::vector<int> testVec = { 1, 2, 3, 4, 4, 5, 5, 5, 6, 7, 8, 9, 10 };
  const auto [value, startIdx, expectedIdx] =
    GENERATE(table<int, size_t, size_t>({ { 5, 0, 5 },
                                          { 5, 6, 5 },
                                          { 5, 7, 5 },
                                          { 5, 2, 5 },
                                          { 1, 0, 0 },
                                          { 5, 8, 13 },
                                          { 5, 13, 13 },
                                          { 5, 100, 13 },
                                          { 11, 0, 13 } }));
  CAPTURE(value, startIdx, expectedIdx);
  CHECK(pu::first_occuring_index(testVec, value, startIdx) == expectedIdx);
  CHECK(pu::first_occuring_index(std::vector<int>{}, value, startIdx) == 0);
}

TEST_CASE("Elements can be found and conditionally added",
          "[VectorUtils][header_tests][utils]")
{
  std::vector<int> testVec;
  CHECK_THROWS(pu::last(testVec));
  testVec.push_back(1);
  testVec.push_back(10000);
  testVec.push_back(99);
  testVec.push_back(-6173800);

  CHECK(pu::last(testVec) == -6173800);

  for (int val : testVec) {
    CHECK(pu::contains(testVec, val));
  }
  CHECK_FALSE(pu::contains(testVec, 100));

  CHECK(testVec.size() == 4);
  pu::addIfNotContained(testVec, 1);
  CHECK(testVec.size() == 4);
  pu::addIfNotContained(testVec, 100);
  CHECK(testVec.size() == 5);
  CHECK(pu::contains(testVec, 100));
  CHECK(pu::last(testVec) == 100);
}

TEST_CASE("Elements are inserted to a sorted vector",
          "[VectorUtils][header_tests][utils]")
{
  std::vector<size_t> vec = { 1, 3, 5, 7, 9 };
  size_t size_before = vec.size();
  pylimer_tools::utils::addToSorted<size_t>(vec, 4);
  CHECK(vec.size() == size_before + 1);
  CHECK(vec[2] == 4);
  pylimer_tools::utils::addToSorted<size_t>(vec, 0);
  for (size_t i = 1; i < vec.size(); ++i) {
    CHECK(vec[i] > vec[i - 1]);
  }
}

TEST_CASE("Row removal works", "[VectorUtils][header_tests][utils]")
{
  SECTION("For 1D vector")
  {
    std::vector<size_t> vec = { 1, 7, 23, 4, 1, 4, 2, 5, 1,
                                2, 3, 4,  5, 6, 7, 8, 9, 10 };
    size_t sizeBefore = vec.size();

    std::vector<size_t> toRemove = std::vector<size_t>({ { 1, 2, 3, 2 } });
    pylimer_tools::utils::removeRows(vec, toRemove);
    CHECK(vec.size() == sizeBefore - 3);
    CHECK(vec[0] == 1);
    CHECK(vec[1] == 1);
    CHECK(vec[2] == 4);
  }

  SECTION("For 2D vector")
  {
    std::vector<std::vector<size_t>> vecOfVecs = {
      { 1, 2, 3, 4, 3 }, { 5, 6, 7 }, { 8, 9, 10 }, {}, { 11, 12, 13, 14, 15 }
    };
    size_t sizeBefore = vecOfVecs.size();
    std::vector<size_t> toRemove = std::vector<size_t>({ { 1, 2, 3, 2 } });
    pylimer_tools::utils::removeRows(vecOfVecs, toRemove);
    CHECK(vecOfVecs.size() == sizeBefore - 3);
    CHECK(vecOfVecs.size() == 2);
    CHECK(vecOfVecs[0][0] == 1);
    CHECK(vecOfVecs[0][1] == 2);
    CHECK(vecOfVecs[0][2] == 3);
    CHECK(vecOfVecs[0].size() == 5);
    CHECK(vecOfVecs[1][0] == 11);
    CHECK(vecOfVecs[1][1] == 12);
    CHECK(vecOfVecs[1].size() == 5);
  }

  SECTION("For Eigen vector")
  {
    Eigen::VectorXd eigenVec = Eigen::VectorXd::LinSpaced(10, 0, 90);
    CHECK(eigenVec.size() == 10);
    CHECK(eigenVec(0) == 0);
    CHECK(eigenVec(1) == 10);
    CHECK(eigenVec(2) == 20);
    std::vector<size_t> toRemove = std::vector<size_t>({ { 1, 2, 3, 2 } });
    pylimer_tools::utils::removeRows(eigenVec, toRemove);
    CHECK(eigenVec.size() == 10 - 3);
    CHECK(eigenVec(0) == 0);
    CHECK(eigenVec(1) == 40);
    CHECK(eigenVec(2) == 50);
  }
}

TEST_CASE("Row removal moves the kept rows",
          "[VectorUtils][header_tests][utils]")
{
  SECTION("Elements do not need to be copyable")
  {
    std::vector<std::unique_ptr<int>> vec;
    for (int i = 0; i < 6; ++i) {
      vec.push_back(std::make_unique<int>(i));
    }
    std::vector<size_t> toRemove = { 2, 5, 3 };
    pu::removeRows(vec, toRemove);
    REQUIRE(vec.size() == 3);
    CHECK(*vec[0] == 0);
    CHECK(*vec[1] == 1);
    CHECK(*vec[2] == 4);
  }

  SECTION("Any subset of rows can be removed")
  {
    constexpr size_t n = 6;
    for (size_t mask = 0; mask < (size_t{ 1 } << n); ++mask) {
      CAPTURE(mask);
      std::vector<std::string> vec;
      Eigen::VectorXi eigenVec(static_cast<Eigen::Index>(n));
      std::vector<std::string> expected;
      std::vector<size_t> toRemove;
      for (size_t i = 0; i < n; ++i) {
        vec.push_back(std::to_string(i));
        eigenVec[static_cast<Eigen::Index>(i)] = static_cast<int>(i);
        if ((mask >> i) & 1U) {
          toRemove.push_back(i);
        } else {
          expected.push_back(std::to_string(i));
        }
      }
      pu::removeRows(vec, toRemove);
      CHECK(vec == expected);
      pu::removeRows(eigenVec, toRemove, true, true);
      REQUIRE(eigenVec.size() == static_cast<Eigen::Index>(expected.size()));
      for (size_t i = 0; i < expected.size(); ++i) {
        CHECK(std::to_string(eigenVec[static_cast<Eigen::Index>(i)]) ==
              expected[i]);
      }
    }
  }

  SECTION("Overlapping ranges of rows, with and without resizing")
  {
    const Eigen::VectorXd original = Eigen::VectorXd::LinSpaced(101, 0, 100);
    for (const unsigned int nrToRemove : { 0U, 1U, 2U, 3U, 7U, 98U }) {
      CAPTURE(nrToRemove);
      const Eigen::Index nRemoved = static_cast<Eigen::Index>(nrToRemove);
      const Eigen::Index nTail = 101 - 3 - nRemoved;
      Eigen::VectorXd resized = original;
      pu::removeRows(resized, 3, nrToRemove);
      REQUIRE(resized.size() == 101 - nRemoved);
      CHECK(resized.head(3) == original.head(3));
      CHECK(resized.tail(nTail) == original.tail(nTail));

      Eigen::VectorXd notResized = original;
      pu::removeRows(notResized, 3, nrToRemove, true);
      REQUIRE(notResized.size() == 101);
      CHECK(notResized.head(resized.size()) == resized);
    }
  }
}

TEST_CASE("Eigen and std vectors can be compared",
          "[Eigen][header_tests][utils]")
{
  const Eigen::ArrayXi eigenVec = Eigen::ArrayXi::LinSpaced(4, 1, 4);
  CHECK(Eigen::operator==(eigenVec, std::vector<int>{ 1, 2, 3, 4 }));
  CHECK_FALSE(Eigen::operator==(eigenVec, std::vector<int>{ 1, 2, 3 }));
  CHECK_FALSE(Eigen::operator==(eigenVec, std::vector<int>{ 1, 2, 3, 5 }));
  CHECK(Eigen::operator==(Eigen::ArrayXi(), std::vector<int>{}));
}

TEST_CASE("Index renumbering works", "[VectorUtils][header_tests][utils]")
{
  std::vector<size_t> testVecWithIndices = {
    15, 1, 2, 3, 4, 5, 7, 9, 10, 13, 14
  };
  std::vector<size_t> removedIndices = { 0, 6, 8, 11, 12 };

  CHECK_THROWS(
    pylimer_tools::utils::getMappingForRenumbering(removedIndices, 16));

  std::ranges::sort(removedIndices, std::greater<size_t>());

  const std::vector<long int> mapping =
    pylimer_tools::utils::getMappingForRenumbering(removedIndices, 16);
  CHECK(mapping.size() == 16);

  CHECK_NOTHROW(
    pylimer_tools::utils::renumberWithMapping(testVecWithIndices, mapping));
  CHECK(testVecWithIndices[0] == 15 - removedIndices.size());
  CHECK(testVecWithIndices[1] == 0);
  CHECK(testVecWithIndices[2] == 1);
  CHECK(testVecWithIndices[3] == 2);
  CHECK(testVecWithIndices[4] == 3);
  CHECK(testVecWithIndices[5] == 4);
  CHECK(testVecWithIndices[6] == 5);

  // removed, too large, and negative values cannot be renumbered
  std::vector<size_t> removedValue = { 1, 6 };
  CHECK_THROWS_AS(pu::renumberWithMapping(removedValue, mapping),
                  std::out_of_range);
  std::vector<std::vector<size_t>> tooLarge = { {}, { 1, 16 } };
  CHECK_THROWS_AS(pu::renumberWithMapping(tooLarge, mapping),
                  std::out_of_range);
  Eigen::ArrayXi negative(2);
  negative << 1, -1;
  CHECK_THROWS_AS(pu::renumberWithMapping(negative, mapping),
                  std::out_of_range);
}

TEST_CASE("Interleaving requires equal sizes",
          "[VectorUtils][header_tests][utils]")
{
  const std::vector<int> odd = { 1, 3 };
  CHECK(pu::interleave(odd, { 2, 4 }) == std::vector<int>{ 1, 2, 3, 4 });
  CHECK_THROWS_AS(pu::interleave(odd, { 2 }), std::invalid_argument);
}

TEST_CASE("Append and Prepend works", "[VectorUtils][header_tests][utils]")
{
  std::vector<size_t> vec = { 1, 2, 3, 4, 5 };
  size_t sizeBefore = vec.size();

  SECTION("Basic, single value")
  {
    pylimer_tools::utils::prepend(vec, { 0 });
    CHECK(vec[0] == 0);
    CHECK(vec[1] == 1);
    pylimer_tools::utils::append(vec, { 6 });
    CHECK(vec[6] == 6);
    CHECK(vec.size() == 7);
  }

  SECTION("Prepend, multiple values")
  {
    pylimer_tools::utils::prepend(vec, { 0, 1, 2 });
    CHECK(vec[0] == 0);
    CHECK(vec[1] == 1);
    CHECK(vec[2] == 2);
    CHECK(vec[3] == 1);
    CHECK(vec.size() == 8);
  }

  SECTION("Append, multiple values")
  {
    pylimer_tools::utils::append(vec, { 3, 4, 5 });
    CHECK(vec[0] == 1);
    CHECK(vec[5] == 3);
    CHECK(vec[6] == 4);
    CHECK(vec[7] == 5);
    CHECK(vec.size() == 8);
  }

  SECTION("Inverse append")
  {
    pylimer_tools::utils::append_inverse(vec, { 10, 11, 12 });
    CHECK(vec[0] == 1);
    CHECK(vec[5] == 12);
    CHECK(vec[6] == 11);
    CHECK(vec.size() == 8);
  }

  SECTION("Inverse prepend")
  {
    pylimer_tools::utils::prepend_inverse(vec, { 7, 8, 9 });
    CHECK(vec[0] == 9);
    CHECK(vec[1] == 8);
    CHECK(vec[2] == 7);
    CHECK(vec[3] == 1);
    CHECK(vec.size() == 8);
  }

  SECTION("Append, with offset")
  {
    pylimer_tools::utils::append(vec, { 3, 4, 5 }, 1, 1);
    CHECK(vec[0] == 1);
    CHECK(vec.size() == sizeBefore + 1);
    CHECK(vec.back() == 4);
    pylimer_tools::utils::append_inverse(vec, { 6, 7, 8, 9, 10 }, 2, 3);
    CHECK(vec.size() == sizeBefore + 1);
    pylimer_tools::utils::append_inverse(vec, { 6, 7, 8, 9, 10 }, 2, 1);
    CHECK(vec.size() == sizeBefore + 3);
    CHECK(vec.back() == 7);
    CHECK(vec[vec.size() - 2] == 8);
  }

  SECTION("Prepend, with offset")
  {
    pylimer_tools::utils::prepend(vec, { 3, 4, 5 }, 1, 1);
    CHECK(vec[0] == 4);
    CHECK(vec[1] == 1);
    CHECK(vec.back() == 5);
    CHECK(vec.size() == sizeBefore + 1);
    pylimer_tools::utils::prepend_inverse(vec, { 6, 7, 8, 9, 10 }, 2, 3);
    CHECK(vec.size() == sizeBefore + 1);
    pylimer_tools::utils::prepend_inverse(vec, { 6, 7, 8, 9, 10 }, 2, 1);
    CHECK(vec.size() == sizeBefore + 3);
    CHECK(vec.back() == 5);
    CHECK(vec[0] == 8);
    CHECK(vec[1] == 7);
    CHECK(vec[2] == 4);
    CHECK(vec[3] == 1);
  }
}

TEST_CASE("Duplicates are removed", "[VectorUtils][header_tests][utils]")
{
  std::vector<size_t> vec = { 1, 7, 77, 7, 3, 3, 3, 4, 4, 2, 2, 4, 4, 5 };
  size_t sizeBefore = vec.size();

  pylimer_tools::utils::sort_remove_duplicates(vec);

  CHECK(vec.size() == sizeBefore - 7);
  CHECK(vec[0] == 1);
  CHECK(vec[1] == 2);
  CHECK(vec[2] == 3);
  CHECK(vec[3] == 4);
  CHECK(vec[4] == 5);
}

TEST_CASE("Maximum value is found", "[VectorUtils][header_tests][utils]")
{
  std::vector<size_t> vec = { 1, 7, 77, 7, 3, 3, 3, 4, 4, 2, 2, 4, 4, 5 };
  size_t maxValue = pylimer_tools::utils::max_element<size_t>(vec, 0);
  CHECK(maxValue == 77);

  std::vector<double> emptyVec;
  CHECK(1. == pylimer_tools::utils::max_element<double>(emptyVec, 1.));

  std::vector<double> nearlyEmptyVec;
  nearlyEmptyVec.push_back(std::numeric_limits<double>::min());
  CHECK(std::numeric_limits<double>::min() ==
        pylimer_tools::utils::max_element<double>(nearlyEmptyVec, 1.));
}

TEST_CASE("Index of element is found", "[VectorUtils][header_tests][utils]")
{
  std::vector<size_t> vec = { 1, 7, 77, 7, 3, 3, 3, 4, 4, 2, 2, 4, 4, 5 };
  size_t index = pylimer_tools::utils::index_of<size_t>(vec, 7);
  CHECK(index == 1);
  index = pylimer_tools::utils::index_of<size_t>(vec, 3);
  CHECK(index == 4);

  CHECK_THROWS(pylimer_tools::utils::index_of<size_t>(vec, 99));

  // same for a different type of vector
  std::vector<double> vecD = { 1.1, 2.2, 3.3, 4.4, 5.5, 6.6 };
  index = pylimer_tools::utils::index_of<double>(vecD, 4.4);
  CHECK(index == 3);
  index = pylimer_tools::utils::index_of<double>(vecD, 6.6);
  CHECK(index == 5);
  CHECK_THROWS(pylimer_tools::utils::index_of<double>(vecD, 7.7));
}

TEST_CASE("Vector equality is checked", "[VectorUtils][header_tests][utils]")
{
  std::vector<size_t> vec1 = { 1, 2, 3, 4, 5 };
  std::vector<size_t> vec2 = { 1, 2, 3, 4, 5 };
  std::vector<size_t> vec3 = { 1, 2, 3, 4, 6 };
  CHECK(vec1 == vec2);
  CHECK_FALSE(vec1 == vec3);
  vec2.push_back(6);
  CHECK_FALSE(vec1 == vec2);
  CHECK_FALSE(vec2 == vec3);

  // similary for a different type of vector
  std::vector<double> vec4 = { 1.1, 2.2, 3.3, 4.4, 5.5 };
  std::vector<double> vec5 = { 1.1, 2.2, 3.3, 4.4, 5.5 };
  std::vector<double> vec6 = { 1.1, 2.2, 3.3, 4.4, 6.6 };
  CHECK(vec4 == vec5);
  CHECK_FALSE(vec4 == vec6);
}

TEST_CASE("Eigen and std::vector equality is checked",
          "[Eigen][VectorUtils][header_tests][utils]")
{
  SECTION("Integer vectors")
  {
    std::vector<int> stdVec = { 1, 2, 3, 4, 5 };
    Eigen::VectorXi eigenVec(5);
    eigenVec << 1, 2, 3, 4, 5;

    CHECK(stdVec == eigenVec);
    CHECK(eigenVec == stdVec);

    stdVec[2] = 10;
    CHECK_FALSE(stdVec == eigenVec);
    CHECK_FALSE(eigenVec == stdVec);

    stdVec = { 1, 2, 3, 4, 5, 6 };
    CHECK_FALSE(stdVec == eigenVec);
    CHECK_FALSE(eigenVec == stdVec);
  }

  SECTION("Double vectors")
  {
    std::vector<double> stdVec = { 1.1, 2.2, 3.3, 4.4, 5.5 };
    Eigen::VectorXd eigenVec(5);
    eigenVec << 1.1, 2.2, 3.3, 4.4, 5.5;

    CHECK(stdVec == eigenVec);
    CHECK(eigenVec == stdVec);

    eigenVec(3) = 4.5;
    CHECK_FALSE(stdVec == eigenVec);
    CHECK_FALSE(eigenVec == stdVec);
  }

  SECTION("Array types")
  {
    std::vector<double> stdVec = { 1.1, 2.2, 3.3, 4.4, 5.5 };
    Eigen::ArrayXd eigenArray(5);
    eigenArray << 1.1, 2.2, 3.3, 4.4, 5.5;

    CHECK(stdVec == eigenArray);
    CHECK(eigenArray == stdVec);
  }

  SECTION("Empty vectors")
  {
    std::vector<int> emptyStdVec;
    Eigen::VectorXi emptyEigenVec(0);

    CHECK(emptyStdVec == emptyEigenVec);
    CHECK(emptyEigenVec == emptyStdVec);
  }

  SECTION("Approximate equality")
  {
    SECTION("Integer vectors")
    {
      std::vector<int> vec1 = { 1, 2, 3, 4, 5 };
      std::vector<int> vec2 = { 1, 2, 3, 4, 5 };
      std::vector<int> vec3 = { 1, 2, 3, 4, 6 };
      CHECK(pu::vector_approx_equal(vec1, vec2));
      CHECK_FALSE(pu::vector_approx_equal(vec1, vec3));
      CHECK(pu::vector_approx_rel_equal(vec1, vec2));
      CHECK_FALSE(pu::vector_approx_rel_equal(vec1, vec3));
      vec2.push_back(6);
      CHECK_FALSE(pu::vector_approx_equal(vec1, vec2, 1e-12, true));
      CHECK_FALSE(pu::vector_approx_equal(vec2, vec3));
      CHECK_FALSE(pu::vector_approx_rel_equal(vec1, vec2, 1e-12, true));
      CHECK_FALSE(pu::vector_approx_rel_equal(vec2, vec3));
    }

    SECTION("Double Eigen vectors")
    {
      Eigen::VectorXd vec4 = Eigen::VectorXd::LinSpaced(6, 1, 6);
      Eigen::VectorXd vec5 = Eigen::VectorXd::LinSpaced(6, 1, 6);
      Eigen::VectorXd vec6 = Eigen::VectorXd::LinSpaced(7, 1, 7);
      CHECK(pu::vector_approx_equal(vec4, vec5));
      CHECK_FALSE(pu::vector_approx_equal(vec4, vec6));
      CHECK(pu::vector_approx_rel_equal(vec4, vec5));
      CHECK_FALSE(pu::vector_approx_rel_equal(vec4, vec6));
    }
  }
}

TEST_CASE("Segment-wise norm is calculated",
          "[VectorUtils][header_tests][utils]")
{
  const Eigen::VectorXd vec1 = Eigen::VectorXd::LinSpaced(6, 1, 6);

  SECTION("Valid segment sizes")
  {
    CHECK(pu::segmentwise_norm(vec1, 1) == vec1);
    const std::vector<double> res6 = pu::segmentwise_norm(vec1, 6);
    CHECK(res6.size() == 1);
    CHECK(res6[0] == std::sqrt(vec1.array().square().sum()));

    const auto [segSize, expectedMean] = GENERATE(table<Eigen::Index, double>(
      { { 1, 3.5 }, { 6, std::sqrt(1. + 4. + 9. + 16. + 25. + 36.) } }));
    CAPTURE(segSize, expectedMean);
    CHECK_THAT(pu::segmentwise_norm_mean(vec1, segSize),
               Catch::Matchers::WithinRel(expectedMean, 1e-12));
  }

  SECTION("Invalid segment sizes throw")
  {
    const Eigen::Index badSeg = GENERATE(0, 5);
    CAPTURE(badSeg);
    CHECK_THROWS(pu::segmentwise_norm(vec1, badSeg));
    CHECK_THROWS(pu::segmentwise_norm_mean(vec1, badSeg));
  }

  SECTION("Empty vector")
  {
    const Eigen::VectorXd emptyVec;
    CHECK(pu::segmentwise_norm(emptyVec, 3).empty());
    CHECK(pu::segmentwise_norm_mean(emptyVec, 3) == 0.0);
  }

  SECTION("Scale homogeneity")
  {
    const double scale = GENERATE(take(5, random(-10.0, 10.0)));
    const Eigen::Index segSize = GENERATE(1, 2, 3, 6);
    CAPTURE(scale, segSize);
    const std::vector<double> baseNorms = pu::segmentwise_norm(vec1, segSize);
    const std::vector<double> scaledNorms =
      pu::segmentwise_norm(scale * vec1, segSize);
    REQUIRE(scaledNorms.size() == baseNorms.size());
    for (size_t i = 0; i < baseNorms.size(); ++i) {
      CHECK_THAT(
        scaledNorms[i],
        Catch::Matchers::WithinRel(std::abs(scale) * baseNorms[i], 1e-12) ||
          Catch::Matchers::WithinAbs(std::abs(scale) * baseNorms[i], 1e-12));
    }
  }
}
