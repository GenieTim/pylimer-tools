#include "../../src/pylimer_tools_cpp/utils/BlockJacobiCg.h"
#include "../../src/pylimer_tools_cpp/utils/ExtraEigenSolvers.h"
#include "../../src/pylimer_tools_cpp/utils/ExtraEigenTypes.h"
#include "../../src/pylimer_tools_cpp/utils/GraphLaplacianUtils.h"
#include "../../src/pylimer_tools_cpp/utils/SparseLDLTSolver.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_range_equals.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <functional>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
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

TEST_CASE("Sparse matrix symmetry check", "[Eigen]")
{
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(2);
  Eigen::SparseMatrix<double> mat1 = Eigen::SparseMatrix<double>(5, 5);

  SECTION("Check passes for a self-adjoint matrix")
  {
    triplets.push_back(Eigen::Triplet<double>(0, 0, 1.0));
    triplets.push_back(Eigen::Triplet<double>(1, 1, 2.0));
    mat1.setFromTriplets(triplets.begin(), triplets.end());

    CHECK(pylimer_tools::utils::isSymmetricSparseMatrix(mat1));
  }

  SECTION("Check fails for a non-self-adjoint matrix")
  {
    triplets.push_back(Eigen::Triplet<double>(0, 0, 1.0));
    triplets.push_back(Eigen::Triplet<double>(1, 1, 2.0));
    triplets.push_back(Eigen::Triplet<double>(0, 1, 3.0));
    mat1.setFromTriplets(triplets.begin(), triplets.end());

    CHECK_FALSE(pylimer_tools::utils::isSymmetricSparseMatrix(mat1));
  }

  SECTION("Check fails for non-symmetric matrix")
  {
    const Eigen::SparseMatrix<double> mat2 = Eigen::SparseMatrix<double>(5, 6);
    CHECK_FALSE(pylimer_tools::utils::isSymmetricSparseMatrix(mat2));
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

TEST_CASE("Invalid serialized data is rejected", "[Eigen][serialization]")
{
  const auto serialize = [](const auto&... values) -> std::string {
    std::ostringstream os;
    cereal::BinaryOutputArchive archive(os);
    archive(values...);
    return os.str();
  };
  const Eigen::Index huge = std::numeric_limits<Eigen::Index>::max() / 4;

  SECTION("Dense dimensions")
  {
    Eigen::VectorXd vec;
    Eigen::MatrixXd mat;
    CHECK_THROWS_AS(pylimer_tools::utils::deserializeFromString(
                      vec, serialize(Eigen::Index{ -1 })),
                    cereal::Exception);
    CHECK_THROWS_AS(
      pylimer_tools::utils::deserializeFromString(vec, serialize(huge)),
      cereal::Exception);
    CHECK_THROWS_AS(pylimer_tools::utils::deserializeFromString(
                      mat, serialize(Eigen::Index{ -2 }, Eigen::Index{ -3 })),
                    cereal::Exception);
    CHECK_THROWS_AS(
      pylimer_tools::utils::deserializeFromString(mat, serialize(huge, huge)),
      cereal::Exception);
  }

  SECTION("Text archives with incompatible fixed dimensions")
  {
    const std::string file = "test_incompatible.json";
    pylimer_tools::utils::serializeToFile(Eigen::MatrixXd::Ones(2, 2).eval(),
                                          file);
    Eigen::VectorXd vec;
    CHECK_THROWS_AS(pylimer_tools::utils::deserializeFromFile(vec, file),
                    cereal::Exception);
    std::filesystem::remove(file);
  }

  SECTION("Sparse dimensions and indices")
  {
    using Index = Eigen::Index;
    using StorageIndex = Eigen::SparseMatrix<double>::StorageIndex;
    Eigen::SparseMatrix<double> mat;
    const auto load = [&mat](const std::string& data) -> void {
      pylimer_tools::utils::deserializeFromString(mat, data);
    };
    const auto serializeRawCSC =
      [](const Index rows,
         const Index cols,
         const Index nnz,
         const std::vector<StorageIndex>& outer,
         const std::vector<StorageIndex>& inner,
         const std::vector<double>& values) -> std::string {
      std::ostringstream os;
      cereal::BinaryOutputArchive archive(os);
      archive(rows, cols, nnz);
      if (!outer.empty()) {
        archive(cereal::binary_data(outer.data(),
                                    outer.size() * sizeof(StorageIndex)));
      }
      if (!inner.empty()) {
        archive(cereal::binary_data(inner.data(),
                                    inner.size() * sizeof(StorageIndex)));
      }
      if (!values.empty()) {
        archive(
          cereal::binary_data(values.data(), values.size() * sizeof(double)));
      }
      return os.str();
    };
    CHECK_THROWS_AS(load(serialize(Index{ -1 }, Index{ 2 }, Index{ 0 })),
                    cereal::Exception);
    CHECK_THROWS_AS(load(serialize(Index{ 2 }, Index{ 2 }, Index{ -1 })),
                    cereal::Exception);
    CHECK_THROWS_AS(load(serialize(Index{ 2 }, Index{ 2 }, Index{ 5 })),
                    cereal::Exception);
    CHECK_THROWS_AS(load(serialize(huge, Index{ 2 }, Index{ 0 })),
                    cereal::Exception);
    // dimensions that are valid, but not backed by any data
    const Index maxIndex = std::numeric_limits<StorageIndex>::max();
    CHECK_THROWS_AS(load(serialize(maxIndex, maxIndex, Index{ 0 })),
                    cereal::Exception);
    CHECK_THROWS_AS(
      load(serializeRawCSC(maxIndex,
                           1,
                           maxIndex,
                           { 0, static_cast<StorageIndex>(maxIndex) },
                           { 0 },
                           {})),
      cereal::Exception);
    // invalid outer pointer bounds/ordering
    CHECK_THROWS_AS(load(serializeRawCSC(2, 2, 1, { 1, 1, 1 }, { 0 }, { 1.0 })),
                    cereal::Exception);
    CHECK_THROWS_AS(load(serializeRawCSC(2, 2, 1, { 0, 2, 1 }, { 0 }, { 1.0 })),
                    cereal::Exception);
    CHECK_THROWS_AS(load(serializeRawCSC(2, 2, 1, { 0, 0, 2 }, { 0 }, { 1.0 })),
                    cereal::Exception);
    // invalid inner indices (out of range, negative, unsorted/duplicate)
    CHECK_THROWS_AS(load(serializeRawCSC(2, 2, 1, { 0, 1, 1 }, { 2 }, { 1.0 })),
                    cereal::Exception);
    CHECK_THROWS_AS(
      load(serializeRawCSC(2, 2, 1, { 0, 1, 1 }, { -1 }, { 1.0 })),
      cereal::Exception);
    CHECK_THROWS_AS(
      load(serializeRawCSC(2, 2, 2, { 0, 2, 2 }, { 1, 1 }, { 1.0, 2.0 })),
      cereal::Exception);

    // a full matrix has the maximum number of non-zeros
    const Eigen::SparseMatrix<double> full =
      Eigen::MatrixXd::Ones(2, 3).sparseView();
    load(pylimer_tools::utils::serializeToString(full));
    CHECK(mat.isCompressed());
    CHECK(mat.toDense() == full.toDense());
    load(pylimer_tools::utils::serializeToString(
      Eigen::SparseMatrix<double>(0, 3)));
    CHECK(mat.rows() == 0);
    CHECK(mat.cols() == 3);
    load(pylimer_tools::utils::serializeToString(
      Eigen::SparseMatrix<double>(3, 0)));
    CHECK(mat.rows() == 3);
    CHECK(mat.cols() == 0);

    // uncompressed matrix round-trips as compressed
    Eigen::SparseMatrix<double> uncompressed(3, 3);
    uncompressed.reserve(Eigen::VectorXi::Constant(3, 3));
    uncompressed.insert(0, 0) = 2.0;
    uncompressed.insert(2, 1) = -3.5;
    REQUIRE_FALSE(uncompressed.isCompressed());
    load(pylimer_tools::utils::serializeToString(uncompressed));
    CHECK(mat.isCompressed());
    CHECK(mat.toDense() == uncompressed.toDense());

    // JSON archive continues to use triplet format
    const std::string jsonFile = "test_sparse.json";
    pylimer_tools::utils::serializeToFile(full, jsonFile);
    Eigen::SparseMatrix<double> fromJson;
    pylimer_tools::utils::deserializeFromFile(fromJson, jsonFile);
    CHECK(fromJson.toDense() == full.toDense());
    std::filesystem::remove(jsonFile);
  }

  SECTION("Random number generator state")
  {
    std::mt19937 rng;
    CHECK_THROWS_AS(pylimer_tools::utils::deserializeFromString(
                      rng, serialize(std::string("1 2 invalid"))),
                    cereal::Exception);
  }

  SECTION("Files that cannot be opened or are truncated")
  {
    Eigen::VectorXd vec = Eigen::VectorXd::Ones(5);
    const std::string missing = "missing-directory/test.bin";
    CHECK_THROWS_WITH(pylimer_tools::utils::serializeToFile(vec, missing),
                      Catch::Matchers::ContainsSubstring("Failed to open"));
    CHECK_THROWS_WITH(pylimer_tools::utils::deserializeFromFile(vec, missing),
                      Catch::Matchers::ContainsSubstring("Failed to open"));

    const std::string file = "test_truncated.bin";
    pylimer_tools::utils::serializeToFile(vec, file);
    std::filesystem::resize_file(file, std::filesystem::file_size(file) - 1);
    CHECK_THROWS_AS(pylimer_tools::utils::deserializeFromFile(vec, file),
                    cereal::Exception);
    std::filesystem::remove(file);
  }

  SECTION("Only binary archives are opened in binary mode")
  {
    using pylimer_tools::utils::getArchiveFormat;
    using pylimer_tools::utils::getArchiveOpenMode;
    CHECK((getArchiveOpenMode(getArchiveFormat("restart.bin")) &
           std::ios::binary) != std::ios::openmode{});
    CHECK((getArchiveOpenMode(getArchiveFormat("restart.json")) &
           std::ios::binary) == std::ios::openmode{});
    CHECK((getArchiveOpenMode(getArchiveFormat("restart.xml")) &
           std::ios::binary) == std::ios::openmode{});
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

TEST_CASE("Gradient descent solvers handle divergence and reused counters",
          "[Eigen][GradientDescent]")
{
  namespace pu = pylimer_tools::utils;
  using Solve = std::function<Eigen::VectorXd(
    const Eigen::MatrixXd&, const Eigen::VectorXd&, int&)>;
  const std::vector<Solve> solvers = {
    [](const Eigen::MatrixXd& A, const Eigen::VectorXd& b, int& iterations) {
      return pu::gradientDescent(A, b, 1e-10, 500, iterations);
    },
    [](const Eigen::MatrixXd& A, const Eigen::VectorXd& b, int& iterations) {
      return pu::gradientDescentBarzilaiBorwein(
        A, b, 0.01, 1e-10, 500, iterations);
    },
    [](const Eigen::MatrixXd& A, const Eigen::VectorXd& b, int& iterations) {
      return pu::gradientDescentHeavyBallBarzilaiBorwein(
        A, b, 0.01, 1e-10, 500, iterations);
    }
  };
  const Solve solve = GENERATE_COPY(from_range(solvers));

  Eigen::MatrixXd A(2, 2);
  A << 3.0, 1.0, 1.0, 2.0;
  Eigen::VectorXd b(2);
  b << 1.0, -1.0;

  // a counter from a previous solve does not count towards the limit
  int iterations = 500;
  const Eigen::VectorXd x = solve(A, b, iterations);
  CHECK(iterations > 0);
  CHECK(iterations < 500);
  CHECK((A * x - b).norm() < 1e-9);

  CHECK(solve(A, Eigen::VectorXd::Zero(2), iterations).norm() == 0.0);
  CHECK(iterations == 0);

  // must not be reported as converged
  b[0] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(solve(A, b, iterations), std::runtime_error);
}

TEST_CASE("Steepest descent throws if it breaks down",
          "[Eigen][GradientDescent]")
{
  const Eigen::MatrixXd indefinite =
    Eigen::Vector2d(1.0, -1.0).asDiagonal().toDenseMatrix();
  int iterations = 0;
  CHECK_THROWS_AS(
    pylimer_tools::utils::gradientDescent(
      indefinite, Eigen::VectorXd::Ones(2), 1e-10, 500, iterations),
    std::runtime_error);
}

TEST_CASE("Laplacian assembly stores the whole diagonal", "[Eigen][Laplacian]")
{
  namespace pu = pylimer_tools::utils;
  // nodes 2 and 4 have no edges
  const Eigen::SparseMatrix<double> L =
    pu::assembleGraphLaplacian({ 0, 1, 2 }, { 1, 3, 2 }, {}, 5);
  CHECK(L.isCompressed());
  CHECK(L.nonZeros() == 5 + 2 * 2);
  CHECK(L.coeff(2, 2) == 0.0);
  CHECK_NOTHROW(pu::validateGraphLaplacian(L));

  Eigen::SparseMatrix<double> withoutDiagonal(3, 3);
  withoutDiagonal.insert(0, 1) = 2.0;
  withoutDiagonal.insert(1, 0) = 2.0;
  withoutDiagonal.makeCompressed();
  CHECK_THROWS_AS(pu::collectDiagonalPointers(withoutDiagonal),
                  std::invalid_argument);
  Eigen::SparseMatrix<double> shifted =
    pu::scaleAndShiftDiagonal(withoutDiagonal, 3.0, 0.0);
  CHECK(shifted.isCompressed());
  CHECK(shifted.nonZeros() == 5);
  const std::vector<double*> diagonal = pu::collectDiagonalPointers(shifted);
  *diagonal[2] = 7.0;
  Eigen::MatrixXd expected(3, 3);
  expected << 0.0, 6.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, 7.0;
  CHECK(Eigen::MatrixXd(shifted) == expected);
}

TEST_CASE("SparseLDLTSolver backends and cost analysis", "[Eigen][SparseLDLT]")
{
  namespace pu = pylimer_tools::utils;
  // random graph with cycles and an isolated node
  std::mt19937_64 rng(5);
  std::uniform_int_distribution<size_t> node(0, 198);
  std::vector<size_t> from(300);
  std::vector<size_t> to(300);
  for (size_t e = 0; e < from.size(); ++e) {
    from[e] = node(rng);
    to[e] = node(rng);
  }
  const Eigen::SparseMatrix<double> A = pu::scaleAndShiftDiagonal(
    pu::assembleGraphLaplacian(from, to, {}, 200), 2.0, 1.0);
  const Eigen::MatrixXd X = Eigen::MatrixXd::Random(200, 3);
  const Eigen::MatrixXd B = A * X;

  std::vector<pu::SparseLDLTBackend> backends = {
    pu::SparseLDLTBackend::PLATFORM_DEFAULT,
    pu::SparseLDLTBackend::SIMPLICIAL_LDLT
  };
#ifdef __APPLE__
  backends.push_back(pu::SparseLDLTBackend::ACCELERATE_LLT);
#else
  CHECK_THROWS_AS(pu::SparseLDLTSolver(pu::SparseLDLTBackend::ACCELERATE_LLT),
                  std::invalid_argument);
#endif
  for (const pu::SparseLDLTBackend backend : backends) {
    pu::SparseLDLTSolver solver(backend);
    CHECK_THROWS_AS(solver.solve(B), std::runtime_error);
    REQUIRE(solver.compute(A));
    CHECK(solver.info() == Eigen::Success);
    Eigen::MatrixXd solution;
    solver.solve(B, solution);
    CHECK((solution - X).norm() < 1e-10);
    const Eigen::VectorXd b = B.col(1);
    CHECK((solver.solve(b) - X.col(1)).norm() < 1e-10);
  }

  const Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> reference(A);
  const Eigen::SparseMatrix<double> factor = reference.matrixL();
  double flops = 0.0;
  for (Eigen::Index col = 0; col < factor.cols(); ++col) {
    const double count = static_cast<double>(factor.col(col).nonZeros());
    flops += count * count;
  }
  const std::optional<pu::CholeskyCost> cost =
    pu::analyzeCholeskyCost(A, 1'000'000);
  REQUIRE(cost.has_value());
  CHECK(cost->factorNonZeros == static_cast<size_t>(factor.nonZeros()));
  CHECK(cost->factorizationFlops == flops);
  CHECK(pu::analyzeCholeskyCost(A, cost->factorNonZeros).has_value());
  CHECK_FALSE(pu::analyzeCholeskyCost(A, cost->factorNonZeros - 1).has_value());
}

TEST_CASE("The heavy ball momentum is limited to its valid range",
          "[ExtraEigen][ExtraEigenSolvers]")
{
  const Eigen::MatrixXd A = Eigen::Vector3d(1., 2., 4.).asDiagonal();
  const Eigen::VectorXd b = Eigen::Vector3d(1., 1., 1.);
  const auto solve = [&](const double momentumCoeff) -> Eigen::VectorXd {
    int iteration = 0;
    return pylimer_tools::utils::gradientDescentHeavyBallBarzilaiBorwein(
      A,
      b,
      0.1,
      1e-10,
      1000,
      iteration,
      Eigen::VectorXd(),
      -1.0,
      nullptr,
      momentumCoeff);
  };
  CHECK(solve(-1.) == solve(0.));
  CHECK(solve(2.) == solve(0.99));
  CHECK(solve(0.7).isApprox(Eigen::Vector3d(1., 0.5, 0.25), 1e-8));
  CHECK_THROWS_AS(solve(std::numeric_limits<double>::quiet_NaN()),
                  std::invalid_argument);
}

TEST_CASE("BlockJacobiCg handles uncompressed matrices, nullspace, and exact "
          "iteration counts",
          "[ExtraEigen][BlockJacobiCg]")
{
  namespace pu = pylimer_tools::utils;

  SECTION("Uncompressed sparse matrix matches compressed solve")
  {
    Eigen::SparseMatrix<double> A(4, 4);
    A.reserve(Eigen::VectorXi::Constant(4, 4));
    A.insert(0, 0) = 4.0;
    A.insert(0, 1) = -1.0;
    A.insert(1, 0) = -1.0;
    A.insert(1, 1) = 4.0;
    A.insert(1, 2) = -1.0;
    A.insert(2, 1) = -1.0;
    A.insert(2, 2) = 4.0;
    A.insert(2, 3) = -1.0;
    A.insert(3, 2) = -1.0;
    A.insert(3, 3) = 4.0;
    REQUIRE_FALSE(A.isCompressed());

    Eigen::MatrixX3d rhs(4, 3);
    rhs << 1.0, 2.0, -1.0, 0.0, 1.0, 3.0, -2.0, 0.5, 1.0, 3.0, -1.0, 2.0;
    Eigen::MatrixX3d sol = Eigen::MatrixX3d::Zero(4, 3);

    const pu::BlockCgResult res =
      pu::solveBlockJacobiCg<3>(A, rhs, sol, 1e-12, 100);
    CHECK(res.allConverged);
    CHECK(res.iterations >= 1);
    CHECK((A * sol - rhs).norm() < 1e-11);
  }

  SECTION("Semi-definite nullspace column deactivates without Inf/NaN")
  {
    Eigen::SparseMatrix<double> A(2, 2);
    A.insert(0, 0) = 1.0;
    A.insert(0, 1) = -1.0;
    A.insert(1, 0) = -1.0;
    A.insert(1, 1) = 1.0;
    A.makeCompressed();

    // Column 0 is inconsistent (in the nullspace of A); columns 1 & 2 are
    // consistent.
    Eigen::MatrixX3d rhs(2, 3);
    rhs << 1.0, 1.0, 0.0, 1.0, -1.0, 0.0;
    Eigen::MatrixX3d sol = Eigen::MatrixX3d::Zero(2, 3);

    const pu::BlockCgResult res =
      pu::solveBlockJacobiCg<3>(A, rhs, sol, 1e-12, 50);
    CHECK_FALSE(res.allConverged);
    CHECK(sol.allFinite());
  }

  SECTION("One-iteration exact convergence reports iterations == 1")
  {
    Eigen::SparseMatrix<double> A(3, 3);
    A.insert(0, 0) = 2.0;
    A.insert(1, 1) = 5.0;
    A.insert(2, 2) = 10.0;
    A.makeCompressed();

    Eigen::MatrixX3d rhs(3, 3);
    rhs << 2.0, 4.0, -6.0, 5.0, -10.0, 15.0, 10.0, 20.0, 30.0;
    Eigen::MatrixX3d sol = Eigen::MatrixX3d::Zero(3, 3);

    const pu::BlockCgResult res =
      pu::solveBlockJacobiCg<3>(A, rhs, sol, 1e-12, 50);
    CHECK(res.allConverged);
    CHECK(res.iterations == 1);
    CHECK((A * sol - rhs).norm() < 1e-12);
  }
}
