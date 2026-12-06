#include "../../src/pylimer_tools_cpp/utils/ExtraEigenTypes.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_range_equals.hpp>
#include <string>
#include <vector>

#ifdef CEREALIZABLE
#include "../../src/pylimer_tools_cpp/utils/CerealUtils.h"
#include <filesystem>
#endif

TEST_CASE("Eigen behaves as required", "[analysis][MEHPSimulator][Eigen]")
{
  SECTION("Summation works with repeated indices")
  {
    Eigen::VectorXd testVec = Eigen::VectorXd::Zero(10);
    Eigen::ArrayXi testIdx = Eigen::ArrayXi::Zero(5);
    testIdx << 0, 0, 5, 5, 1;
    testVec(testIdx) += Eigen::VectorXd::Ones(5);
    REQUIRE_THAT(testVec[5], Catch::Matchers::WithinRel(2., 1e-5));
    REQUIRE_THAT(testVec[0], Catch::Matchers::WithinRel(2., 1e-5));
    REQUIRE_THAT(testVec[1], Catch::Matchers::WithinRel(1., 1e-5));
    REQUIRE(testVec[2] == 0.0);
  }

  SECTION("Summation works with different repeated indices")
  {
    Eigen::VectorXd testVec = Eigen::VectorXd::Zero(10);
    Eigen::ArrayXi testIdx = Eigen::ArrayXi::Zero(5);
    testIdx << 0, 0, 5, 5, 1;
    Eigen::ArrayXi testIdx2 = Eigen::ArrayXi::Zero(5);
    testIdx2 << 5, 0, 5, 1, 5;
    Eigen::VectorXd seq = Eigen::VectorXd::Zero(7);
    seq << 0, 1, 2, 3, 4, 5, 6;
    Eigen::VectorXd resultsVec = Eigen::VectorXd::Zero(5);
    resultsVec = seq(testIdx) + seq(testIdx2);
    REQUIRE_THAT(resultsVec[0], Catch::Matchers::WithinRel(5., 1e-5));
    REQUIRE_THAT(resultsVec[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(resultsVec[2], Catch::Matchers::WithinRel(10., 1e-5));
    REQUIRE_THAT(resultsVec[3], Catch::Matchers::WithinRel(6., 1e-5));
    REQUIRE_THAT(resultsVec[4], Catch::Matchers::WithinRel(6., 1e-5));
  }

  SECTION("Casting bool to double results in 1.0/0.0")
  {
    const int bit = GENERATE(take(20, random(0, 1)));
    Eigen::Array<bool, 1, 2> boolArray;
    boolArray[0] = (bit == 1);
    boolArray[1] = (bit != 1);
    const Eigen::ArrayXd castedBoolArray = boolArray.cast<double>();
    for (Eigen::Index i = 0; i < boolArray.size(); ++i) {
      if (boolArray[i]) {
        CHECK(castedBoolArray[i] == 1.0);
      } else {
        CHECK(castedBoolArray[i] + 1e-5 == 1e-5);
      }
    }
  }

  SECTION("Empty vectors are empty")
  {
    Eigen::VectorXd v = Eigen::VectorXd::Zero(0);
    CHECK(v.size() == 0);
    Eigen::ArrayXi a = Eigen::ArrayXi::Zero(0);
    CHECK(a.size() == 0);
  }

  // SECTION("Vector addition/subtraction is as expected")
  // {
  //   Eigen::Vector3d coords = Eigen::Vector3d::Zero();
  //   coords << 15.0609, 1.663, 2.32802;
  //   Eigen::Vector3d other = Eigen::Vector3d::Zero();
  //   other << 12.2155, 1.36349, 6.70744;

  //   Eigen::Vector3d offset = Eigen::Vector3d::Zero();
  //   offset << -0., -0., -0.;

  //   Eigen::Vector3d diff = other - coords + offset;
  //   CHECK(diff[0] == Catch::Approx(-2.84534));
  //   CHECK(diff[1] == Catch::Approx(-0.299508));
  //   CHECK(diff[2] == Catch::Approx(4.37942));
  // }

  SECTION("Entries can be swapped")
  {
    Eigen::VectorXi testVec(11);
    testVec = Eigen::VectorXi::LinSpaced(11, 0, 10);
    CHECK(testVec[4] == 4);
    std::swap(testVec[3], testVec[4]);
    CHECK(testVec[3] == 4);
  }
}

TEST_CASE("Eigen Median computation", "[Eigen]")
{
  SECTION("Known medians and non-mutation")
  {
    const auto [values, expected] = GENERATE(table<std::vector<double>, double>(
      { { { 0., 1., 2., 3., 4., 5., 6., 7., 8., 9., 10. }, 5.0 },
        { { 3., 4., 1., 1., 1., 3.5, 4., 1., 1., 1. }, 1.0 },
        { { 1.0 }, 1.0 },
        { { 5.0, 1.0, 4.0, 2.0, 3.0 }, 3.0 },
        { { 0.0, 0.0, 0.0 }, 0.0 } }));
    Eigen::VectorXd vec = Eigen::Map<const Eigen::VectorXd>(
      values.data(), static_cast<Eigen::Index>(values.size()));
    const Eigen::VectorXd original = vec;
    CHECK(Eigen::median(vec) == expected);
    CHECK(vec == original);
  }

  SECTION("Affine invariance")
  {
    const double shift = GENERATE(take(5, random(-100.0, 100.0)));
    const double scale = GENERATE(take(5, random(-100.0, 100.0)));
    CAPTURE(shift, scale);
    Eigen::VectorXd vec(5);
    vec << 5.0, 1.0, 4.0, 2.0, 3.0;
    const double m = Eigen::median(vec);
    const Eigen::VectorXd transformed = scale * vec.array() + shift;
    CHECK_THAT(Eigen::median(transformed),
               Catch::Matchers::WithinRel(scale * m + shift, 1e-9) ||
                 Catch::Matchers::WithinAbs(scale * m + shift, 1e-9));
  }
}

TEST_CASE("Self adjoint check", "[Eigen]")
{
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(2);
  Eigen::SparseMatrix<double> mat1 = Eigen::SparseMatrix<double>(5, 5);

  SECTION("Check passes for a self-adjoint matrix")
  {
    triplets.push_back(Eigen::Triplet<double>(0, 0, 1.0));
    triplets.push_back(Eigen::Triplet<double>(1, 1, 2.0));
    mat1.setFromTriplets(triplets.begin(), triplets.end());

    CHECK(Eigen::isSelfAdjoint(mat1));
  }

  SECTION("Check fails for a non-self-adjoint matrix")
  {
    triplets.push_back(Eigen::Triplet<double>(0, 0, 1.0));
    triplets.push_back(Eigen::Triplet<double>(1, 1, 2.0));
    triplets.push_back(Eigen::Triplet<double>(0, 1, 3.0));
    mat1.setFromTriplets(triplets.begin(), triplets.end());

    CHECK_FALSE(Eigen::isSelfAdjoint(mat1));
  }

  SECTION("Check fails for non-symmetric matrix")
  {
    const Eigen::SparseMatrix<double> mat2 = Eigen::SparseMatrix<double>(5, 6);
    CHECK_FALSE(Eigen::isSelfAdjoint(mat2));
  }
}

#ifdef CEREALIZABLE
TEST_CASE("Eigen serialization with cereal", "[Eigen][serialization]")
{
  const std::string ext = GENERATE(".bin", ".json");
  CAPTURE(ext);

  SECTION("VectorXd serialization")
  {
    Eigen::VectorXd original(5);
    original << 1.5, 2.7, -3.14, 0.0, 42.42;

    const std::string file = "test_vector" + ext;
    pylimer_tools::utils::serializeToFile(original, file);

    Eigen::VectorXd deserialized;
    pylimer_tools::utils::deserializeFromFile(deserialized, file);

    CHECK_THAT(deserialized,
               Catch::Matchers::RangeEquals(
                 original, [](const double a, const double b) {
                   return Catch::Matchers::WithinRel(b, 1e-5).match(a) ||
                          Catch::Matchers::WithinAbs(b, 1e-12).match(a);
                 }));

    std::filesystem::remove(file);
  }

  SECTION("ArrayXi serialization")
  {
    Eigen::ArrayXi original(6);
    original << 1, -5, 0, 100, -999, 42;

    const std::string file = "test_array" + ext;
    pylimer_tools::utils::serializeToFile(original, file);

    Eigen::ArrayXi deserialized;
    pylimer_tools::utils::deserializeFromFile(deserialized, file);

    REQUIRE(deserialized.size() == original.size());
    for (int i = 0; i < original.size(); ++i) {
      CHECK(deserialized[i] == original[i]);
    }

    std::filesystem::remove(file);
  }

  SECTION("Empty vector serialization")
  {
    const Eigen::VectorXd emptyVector = Eigen::VectorXd::Zero(0);

    const std::string file = "test_empty" + ext;
    pylimer_tools::utils::serializeToFile(emptyVector, file);

    Eigen::VectorXd deserializedEmpty;
    pylimer_tools::utils::deserializeFromFile(deserializedEmpty, file);

    CHECK(deserializedEmpty.size() == 0);

    std::filesystem::remove(file);
  }
}
#endif

#ifdef OPENMP_FOUND
TEST_CASE("OpenMP Eigen reduction works", "[Eigen][OpenMP]")
{
  SECTION("VectorXd parallel reduction")
  {
    const int numElements = 100;
    const int numIterations = 500;
    Eigen::VectorXd expected = Eigen::VectorXd::Zero(numElements);
    Eigen::VectorXd reduced = Eigen::VectorXd::Zero(numElements);

    for (int i = 0; i < numIterations; ++i) {
      expected.array() += static_cast<double>(i + 1);
    }

#pragma omp parallel for reduction(+ : reduced) schedule(static)
    for (int i = 0; i < numIterations; ++i) {
      Eigen::VectorXd local =
        Eigen::VectorXd::Constant(numElements, static_cast<double>(i + 1));
      reduced += local;
    }

    CHECK_THAT(reduced,
               Catch::Matchers::RangeEquals(
                 expected, [](const double a, const double b) {
                   return Catch::Matchers::WithinRel(b, 1e-5).match(a);
                 }));
  }

  SECTION("Matrix3d parallel reduction")
  {
    const int numIterations = 200;
    Eigen::Matrix3d expected = Eigen::Matrix3d::Zero();
    Eigen::Matrix3d reduced = Eigen::Matrix3d::Zero();

    for (int i = 0; i < numIterations; ++i) {
      Eigen::Matrix3d m;
      m << i, i * 2, i * 3, i * 4, i * 5, i * 6, i * 7, i * 8, i * 9;
      expected += m;
    }

#pragma omp parallel for reduction(+ : reduced) schedule(static)
    for (int i = 0; i < numIterations; ++i) {
      Eigen::Matrix3d m;
      m << i, i * 2, i * 3, i * 4, i * 5, i * 6, i * 7, i * 8, i * 9;
      reduced += m;
    }

    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        CHECK_THAT(reduced(r, c),
                   Catch::Matchers::WithinRel(expected(r, c), 1e-5) ||
                     Catch::Matchers::WithinAbs(expected(r, c), 1e-12));
      }
    }
  }
}
#endif
