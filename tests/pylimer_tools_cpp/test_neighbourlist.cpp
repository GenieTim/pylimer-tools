#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/EigenNeighbourList.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/utils/MCUniverseGenerator.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_range_equals.hpp>
#include <cmath>
#include <filesystem>
#include <limits>
#include <numbers>
#include <random>
#include <span>
#include <string>
#include <tuple>
#include <vector>

namespace pe = pylimer_tools::entities;

TEST_CASE("Random coordinates EigenNeighbourList",
          "[entity][EigenNeighbourList][long]")
{
  int numAtoms = 8300;
  Eigen::VectorXd coordinates = Eigen::VectorXd::Random(numAtoms * 3) * 100.;
  pe::Box box = pe::Box(14, 14, 14);
  const double cutoff = GENERATE(0.5, 1.0, 2.0);
  CAPTURE(cutoff);
  pe::EigenNeighbourList neighbourList =
    pe::EigenNeighbourList(coordinates, box, cutoff, 1.0);
  CHECK(neighbourList == neighbourList);
  // pre-allocate the neighbor indices array
  Eigen::ArrayXi neighbors = Eigen::ArrayXi(static_cast<int>(
    numAtoms * (std::ceil((3.1 * cutoff) * (3.1 * cutoff) * (3.1 * cutoff)) /
                box.getVolume())));

  for (int i = 0; i < numAtoms; ++i) {
    int numNeighbors = neighbourList.getIndicesCloseToCoordinates(
      neighbors, coordinates.segment(3 * i, 3), cutoff);

    std::vector<size_t> relevantNeighbors;
    std::vector<size_t> relevantPairs;
    for (Eigen::Index neigh_idx = 0;
         neigh_idx < static_cast<Eigen::Index>(numNeighbors);
         ++neigh_idx) {
      const int j = neighbors[neigh_idx];
      if (j <= i) {
        continue;
      }
      Eigen::Vector3d pairdistance =
        coordinates.segment(3 * i, 3) - coordinates.segment(3 * j, 3);
      box.handlePBC(pairdistance);
      const double rNorm = pairdistance.norm();
      if (rNorm >= cutoff || rNorm < 1e-12) {
        continue;
      }

      relevantNeighbors.push_back(static_cast<size_t>(j));
    }
    for (int j = i + 1; j < numAtoms; ++j) {
      Eigen::Vector3d pairdistance =
        coordinates.segment(3 * i, 3) - coordinates.segment(3 * j, 3);
      box.handlePBC(pairdistance);
      const double rNorm = pairdistance.norm();
      if (rNorm >= cutoff || rNorm < 1e-12) {
        continue;
      }

      relevantPairs.push_back(static_cast<size_t>(j));
    }

    CHECK(relevantPairs.size() == relevantNeighbors.size());
    std::sort(relevantPairs.begin(), relevantPairs.end());
    std::sort(relevantNeighbors.begin(), relevantNeighbors.end());

    CHECK(relevantNeighbors == relevantPairs);
  }
  CHECK(true);
}

TEST_CASE("Manually accurate EigenNeighbourList",
          "[entity][EigenNeighbourList]")
{
  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  const pe::Box box = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);
  universe.setBox(box);
  universe.addAtoms({ { 1, 2, 3, 4, 5, 6, 7, 8 } },     // id
                    { { 2, 1, 1, 1, 2, 1, 1, 1 } },     // type
                    { { 1, 2, 3, 4, 9, -10, -9, -8 } }, // x
                    { { 1, 2, 3, 4, 9, -10, -9, -8 } }, // y
                    { { 1, 2, 3, 4, 9, -10, -9, -8 } }, // z
                    { { 0, 0, 0, 0, 1, 2, 2, 2 } },     // nx
                    { { 0, 0, 0, 0, 1, 2, 2, 2 } },     // ny
                    { { 0, 0, 0, 0, 1, 2, 2, 2 } }      // nz
  );

  Eigen::VectorXd coordinates = universe.getUnwrappedVertexCoordinates(box);
  pe::EigenNeighbourList neighbourList =
    pe::EigenNeighbourList(coordinates, universe.getBox(), 2.0, 1.0);

  SECTION("getIndicesCloseToCoordinates counts for specific atoms and cutoffs")
  {
    long int atomId = 0;
    double queryCutoff = 0.0;
    Eigen::Index expectedSize = 0;
    std::tie(atomId, queryCutoff, expectedSize) =
      GENERATE(table<long int, double, Eigen::Index>({
        { 2, 1.0, 3 },
        { 2, 2.0, 4 },
        { 1, 2.0, 3 },
      }));
    CAPTURE(atomId, queryCutoff);
    const Eigen::ArrayXi neighbours =
      neighbourList.getIndicesCloseToCoordinates(
        coordinates.segment(3 * universe.getIdxByAtomId(atomId), 3),
        queryCutoff);
    CHECK(neighbours.size() == expectedSize);
  }

  std::vector<std::vector<pe::bucket_idx_t>> buckets =
    neighbourList.getNeighbourBuckets();
  Eigen::ArrayXi resizableResults = Eigen::ArrayXi(10);
  std::vector<pe::coordinate_idx_t> indices;
  Eigen::VectorXi bucketSizes = neighbourList.getNeighbourBucketSizes();
  for (size_t bucketIndex = 0; bucketIndex < buckets.size(); ++bucketIndex) {
    CHECK(
      buckets[bucketIndex].size() ==
      static_cast<size_t>(bucketSizes[static_cast<Eigen::Index>(bucketIndex)]));
    Eigen::Vector3d centralCoordinates =
      neighbourList.getCentralCoordinatesOfBucket(bucketIndex);
    indices = neighbourList.getCombinedBucketIndicesForCoordinates(
      centralCoordinates, 0.01);
    CHECK(indices.size() == 1);
    CHECK(static_cast<size_t>(indices[0]) == bucketIndex);
    // small enough cut-off to only query this one bucket
    Eigen::ArrayXi atomsInThisBucket =
      neighbourList.getIndicesCloseToCoordinates(centralCoordinates, 0.01);
    CHECK(atomsInThisBucket.size() ==
          bucketSizes[static_cast<Eigen::Index>(bucketIndex)]);
    int numA = neighbourList.getIndicesCloseToCoordinates(
      resizableResults, centralCoordinates, 0.01);
    CHECK(numA == bucketSizes[static_cast<Eigen::Index>(bucketIndex)]);
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(numA); ++i) {
      CHECK(atomsInThisBucket[i] == resizableResults[i]);
    }
  }
  CHECK(buckets.size() == 10 * 10 * 10);

  SECTION("getCombinedBucketIndicesForCoordinates counts for corner and "
          "interior points")
  {
    double coordVal = 0.0;
    double bucketCutoff = 0.0;
    size_t expectedBuckets = 0;
    std::tie(coordVal, bucketCutoff, expectedBuckets) =
      GENERATE(table<double, double, size_t>({
        { 0.0, 1.9, 8 },
        { 0.0, 0.2, 8 },
        { 1.0, 2.0, 9 * 3 },
        { 1.0, 0.2, 1 },
      }));
    CAPTURE(coordVal, bucketCutoff);
    const Eigen::Vector3d queryVec(coordVal, coordVal, coordVal);
    const std::vector<pe::coordinate_idx_t> matchedIndices =
      neighbourList.getCombinedBucketIndicesForCoordinates(queryVec,
                                                           bucketCutoff);
    CHECK(matchedIndices.size() == expectedBuckets);
  }
}

TEST_CASE("EigenNeighbourList Works as intended",
          "[entity][EigenNeighbourList]")
{
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(3 * 20);
  // one diagonal line of coordinates, breaking outside the box boundaries
  for (int i = 0; i < 20; ++i) {
    coordinates.segment(3 * i, 3) = Eigen::Vector3d(i, i, i);
  }
  pe::Box box = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);

  double distanceBetweenAtoms = std::sqrt(3.);

  pe::EigenNeighbourList neighbourList =
    pe::EigenNeighbourList(coordinates, box, 1.1 * distanceBetweenAtoms);

  double factor = 0.0;
  bool expectDefaultCutoff = true;
  std::tie(factor, expectDefaultCutoff) =
    GENERATE(table<double, bool>({ { 1.1, true }, { 1.3, false } }));
  CAPTURE(factor, expectDefaultCutoff);

  Eigen::ArrayXi neighbours;
  for (int i = 0; i < 20; ++i) {
    INFO("Checking neighbours of atom " << i << " with factor " << factor);
    const int nFound =
      neighbourList.getIndicesCloseToCoordinates(neighbours,
                                                 coordinates.segment(3 * i, 3),
                                                 factor * distanceBetweenAtoms,
                                                 expectDefaultCutoff);

    CHECK(nFound >= 3);
    CHECK(neighbourList.countIndicesCloseToCoordinates(
            coordinates.segment(3 * i, 3), factor * distanceBetweenAtoms) ==
          nFound);
    // expect one of the neighbours to be itself, one before and one after
    bool foundItself = false;
    bool foundBefore = false;
    bool foundAfter = false;
    for (Eigen::Index j = 0; j < static_cast<Eigen::Index>(nFound); ++j) {
      foundItself = (neighbours[j] == i) || foundItself;
      foundBefore = (neighbours[j] == ((20 + (i - 1)) % 20)) || foundBefore;
      foundAfter = (neighbours[j] == ((i + 1) % 20)) || foundAfter;
    }
    CHECK(foundItself);
    CHECK(foundBefore);
    CHECK(foundAfter);
  }
}

#ifdef CEREALIZABLE
TEST_CASE("EigenNeighbourList can be serialized and deserialized",
          "[EigenNeighbourList][entity][serialization]")
{
  pe::Box box = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.);
  Eigen::VectorXd coordinates = Eigen::VectorXd::Random(3 * 10);
  pe::EigenNeighbourList neighbourList =
    pe::EigenNeighbourList(coordinates, box, std::numbers::pi);
  std::string neighbourListStr =
    pylimer_tools::utils::serializeToString(neighbourList);
  pe::EigenNeighbourList deserializedNeighbourList;
  pylimer_tools::utils::deserializeFromString(deserializedNeighbourList,
                                              neighbourListStr);
  CHECK(neighbourList == deserializedNeighbourList);

  Eigen::VectorXd coordinates2 = Eigen::VectorXd::Random(3 * 10);
  neighbourList.resetCoordinates(coordinates2);
  CHECK(neighbourList != deserializedNeighbourList);
}
#endif

TEST_CASE("EigenNeighbourList diagnostic validateWhyNotIncluded works",
          "[EigenNeighbourList][entity]")
{
  pe::Box box = pe::Box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(6);
  coordinates << 1.0, 1.0, 1.0, 8.0, 8.0, 8.0;
  pe::EigenNeighbourList neighbourList =
    pe::EigenNeighbourList(coordinates, box, 2.0);

  // Default cutoff, target outside and inside
  CHECK_NOTHROW(neighbourList.validateWhyNotIncluded(
    Eigen::Vector3d(1.0, 1.0, 1.0), Eigen::Vector3d(8.0, 8.0, 8.0)));
  CHECK_NOTHROW(neighbourList.validateWhyNotIncluded(
    Eigen::Vector3d(1.0, 1.0, 1.0), Eigen::Vector3d(1.5, 1.5, 1.5), 2.0));

  // Custom cutoff, target outside and inside
  CHECK_NOTHROW(neighbourList.validateWhyNotIncluded(
    Eigen::Vector3d(1.0, 1.0, 1.0), Eigen::Vector3d(8.0, 8.0, 8.0), 1.0));
  CHECK_NOTHROW(neighbourList.validateWhyNotIncluded(
    Eigen::Vector3d(1.0, 1.0, 1.0), Eigen::Vector3d(2.0, 2.0, 2.0), 1.5));
}

TEST_CASE("EigenNeighbourList handles small boxes and non-unit scaling factors "
          "without duplicates or misses",
          "[EigenNeighbourList][entity]")
{
  const pe::Box smallBox = pe::Box(0.0, 2.5, 0.0, 2.5, 0.0, 2.5);
  const int numAtoms = 40;
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(3 * numAtoms);
  for (int i = 0; i < numAtoms; ++i) {
    coordinates[3 * i + 0] = std::fmod(0.37 * i, 2.5);
    coordinates[3 * i + 1] = std::fmod(0.61 * i, 2.5);
    coordinates[3 * i + 2] = std::fmod(0.83 * i, 2.5);
  }

  SECTION("Small box recall across scaling factors")
  {
    const double scalingFactor = GENERATE(1.0, 1.5, 3.0);
    CAPTURE(scalingFactor);
    const double cutoff = 1.1;
    const pe::EigenNeighbourList constList(
      coordinates, smallBox, cutoff, scalingFactor);
    CHECK(constList.checkIfCoordinatesAreCurrent(coordinates));
    CHECK(constList.getNumBinnedCoordinates() == numAtoms);

    Eigen::VectorXd perturbed = coordinates;
    perturbed[0] += 1.25;
    CHECK_FALSE(constList.checkIfCoordinatesAreCurrent(perturbed));

    Eigen::ArrayXi neighbours(4);
    for (int i = 0; i < numAtoms; ++i) {
      const Eigen::Vector3d query = coordinates.segment<3>(3 * i);
      const int nFound =
        constList.getIndicesCloseToCoordinates(neighbours, query, cutoff, true);

      // Must never return duplicate atom indices on small periodic grids
      std::vector<int> returned(neighbours.data(), neighbours.data() + nFound);
      std::sort(returned.begin(), returned.end());
      CHECK(std::adjacent_find(returned.begin(), returned.end()) ==
            returned.end());

      // Must recall every true PBC neighbour within cutoff
      for (int j = 0; j < numAtoms; ++j) {
        Eigen::Vector3d diff = query - coordinates.segment<3>(3 * j);
        smallBox.handlePBC(diff);
        if (diff.norm() < cutoff) {
          CHECK(std::binary_search(returned.begin(), returned.end(), j));
        }
      }
    }
  }

  SECTION("Single-bucket and empty neighbour list preserve preallocated buffer")
  {
    const pe::EigenNeighbourList emptyList(
      Eigen::VectorXd(0), pe::Box(1.0, 1.0, 1.0), 2.0, 1.0);
    Eigen::ArrayXi preallocated(16);
    const int count = emptyList.getIndicesCloseToCoordinates(
      preallocated, Eigen::Vector3d::Zero(), 2.0, true);
    CHECK(count == 0);
    CHECK(preallocated.size() == 16);
  }
}

TEST_CASE("EigenNeighbourList handles asymmetric box origins",
          "[EigenNeighbourList][entity]")
{
  const double originShift = GENERATE(take(3, random(-10.0, 10.0)));
  const pe::Box asymBox(1.0 + originShift,
                        11.0 + originShift,
                        2.0 - originShift,
                        12.0 - originShift,
                        -3.0 + 0.5 * originShift,
                        7.0 + 0.5 * originShift);
  const int numAtoms = 30;
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(3 * numAtoms);
  for (int i = 0; i < numAtoms; ++i) {
    coordinates[3 * i + 0] = 1.0 + originShift + std::fmod(1.73 * i, 10.0);
    coordinates[3 * i + 1] = 2.0 - originShift + std::fmod(2.41 * i, 10.0);
    coordinates[3 * i + 2] =
      -3.0 + 0.5 * originShift + std::fmod(3.17 * i, 10.0);
  }

  const double defaultCutoff = 2.0;
  const pe::EigenNeighbourList nl(coordinates, asymBox, defaultCutoff, 1.0);
  CHECK(nl.checkIfCoordinatesAreCurrent(coordinates));

  const std::vector<std::vector<pe::coordinate_idx_t>> buckets =
    nl.getNeighbourBuckets();
  for (size_t b = 0; b < buckets.size(); ++b) {
    const Eigen::Vector3d center =
      nl.getCentralCoordinatesOfBucket(static_cast<int>(b));
    const std::vector<pe::bucket_idx_t> matched =
      nl.getCombinedBucketIndicesForCoordinates(center, 0.01);
    REQUIRE(matched.size() == 1);
    CHECK(static_cast<size_t>(matched[0]) == b);
  }

  Eigen::ArrayXi neighbours(8);
  const double queryCutoff = GENERATE(2.0, 2.7, 3.5);
  CAPTURE(queryCutoff);
  for (int i = 0; i < numAtoms; ++i) {
    const Eigen::Vector3d query = coordinates.segment<3>(3 * i);
    const int nFound =
      nl.getIndicesCloseToCoordinates(neighbours, query, queryCutoff);
    std::vector<int> returned(neighbours.data(), neighbours.data() + nFound);
    std::sort(returned.begin(), returned.end());
    CHECK(std::adjacent_find(returned.begin(), returned.end()) ==
          returned.end());

    for (int j = 0; j < numAtoms; ++j) {
      Eigen::Vector3d diff = query - coordinates.segment<3>(3 * j);
      asymBox.handlePBC(diff);
      if (diff.norm() < queryCutoff) {
        CHECK(std::binary_search(returned.begin(), returned.end(), j));
      }
    }

    const int nHigher =
      nl.getHigherIndicesWithinCutoff(neighbours, coordinates, i, queryCutoff);
    std::vector<int> higherReturned(neighbours.data(),
                                    neighbours.data() + nHigher);
    std::sort(higherReturned.begin(), higherReturned.end());

    std::vector<int> expectedHigher;
    for (int j = i + 1; j < numAtoms; ++j) {
      Eigen::Vector3d diff = query - coordinates.segment<3>(3 * j);
      asymBox.handlePBC(diff);
      if (diff.norm() < queryCutoff) {
        expectedHigher.push_back(j);
      }
    }
    CHECK_THAT(higherReturned, Catch::Matchers::RangeEquals(expectedHigher));
  }
}

TEST_CASE("EigenNeighbourList handles sheared boxes accurately",
          "[EigenNeighbourList][entity]")
{
  const double shearGamma = GENERATE(0.5, -0.8, 1.5);
  const int shearDir = GENERATE(0, 1);
  CAPTURE(shearGamma, shearDir);

  pe::Box shearedBox(1.0, 11.0, -2.0, 8.0, 0.0, 10.0);
  shearedBox.applySimpleShear(shearGamma, shearDir);

  const int numAtoms = 45;
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(3 * numAtoms);
  for (int i = 0; i < numAtoms; ++i) {
    coordinates[3 * i + 0] = 1.0 + std::fmod(1.37 * i, 10.0);
    coordinates[3 * i + 1] = -2.0 + std::fmod(2.19 * i, 10.0);
    coordinates[3 * i + 2] = std::fmod(2.83 * i, 10.0);
  }

  const double defaultCutoff = 2.0;
  const pe::EigenNeighbourList nl(coordinates, shearedBox, defaultCutoff, 1.0);

  const std::vector<std::vector<pe::coordinate_idx_t>> buckets =
    nl.getNeighbourBuckets();
  for (size_t b = 0; b < buckets.size(); ++b) {
    const Eigen::Vector3d center =
      nl.getCentralCoordinatesOfBucket(static_cast<int>(b));
    const std::vector<pe::bucket_idx_t> matched =
      nl.getCombinedBucketIndicesForCoordinates(center, 0.01);
    REQUIRE(matched.size() == 1);
    CHECK(static_cast<size_t>(matched[0]) == b);
  }

  Eigen::ArrayXi neighbours(8);
  const double queryCutoff = GENERATE(2.0, 2.6, 3.2);
  CAPTURE(queryCutoff);
  for (int i = 0; i < numAtoms; ++i) {
    const Eigen::Vector3d query = coordinates.segment<3>(3 * i);
    const int nFound =
      nl.getIndicesCloseToCoordinates(neighbours, query, queryCutoff);
    std::vector<int> returned(neighbours.data(), neighbours.data() + nFound);
    std::sort(returned.begin(), returned.end());
    CHECK(std::adjacent_find(returned.begin(), returned.end()) ==
          returned.end());

    for (int j = 0; j < numAtoms; ++j) {
      Eigen::Vector3d diff = query - coordinates.segment<3>(3 * j);
      shearedBox.handlePBC(diff);
      if (diff.norm() < queryCutoff) {
        CHECK(std::binary_search(returned.begin(), returned.end(), j));
      }
    }

    const int nHigher =
      nl.getHigherIndicesWithinCutoff(neighbours, coordinates, i, queryCutoff);
    std::vector<int> higherReturned(neighbours.data(),
                                    neighbours.data() + nHigher);
    std::sort(higherReturned.begin(), higherReturned.end());

    std::vector<int> expectedHigher;
    for (int j = i + 1; j < numAtoms; ++j) {
      Eigen::Vector3d diff = query - coordinates.segment<3>(3 * j);
      shearedBox.handlePBC(diff);
      if (diff.norm() < queryCutoff) {
        expectedHigher.push_back(j);
      }
    }
    CHECK_THAT(higherReturned, Catch::Matchers::RangeEquals(expectedHigher));
  }
}

TEST_CASE("EigenNeighbourList getHigherIndicesWithinCutoff strict boundary "
          "and validation",
          "[EigenNeighbourList][entity]")
{
  const pe::Box box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
  Eigen::VectorXd coords(15);
  // 0: (0,0,0), 1: (1,0,0) [dist=1], 2: (2,0,0) [dist=2 == cutoff],
  // 3: (9,0,0) [PBC dist=1], 4: (0.5,0,0) [dist=0.5]
  coords << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0, 0.0, 0.0, 9.0, 0.0, 0.0, 0.5,
    0.0, 0.0;

  const pe::EigenNeighbourList nl(coords, box, 2.0);
  Eigen::ArrayXi result;

  int sourceIdx = 0;
  std::vector<int> expectedIndices;
  // Atom 2 is at exact distance 2.0 from 0, so strict < excludes it.
  // From atom 3: only higher index is 4, PBC dist between (9,0,0) and (0.5,0,0)
  // is 1.5 < 2.0.
  // From atom 4: no higher indices exist.
  std::tie(sourceIdx, expectedIndices) = GENERATE(table<int, std::vector<int>>({
    { 0, { 1, 3, 4 } },
    { 3, { 4 } },
    { 4, {} },
  }));
  CAPTURE(sourceIdx);

  const int nFound =
    nl.getHigherIndicesWithinCutoff(result, coords, sourceIdx, 2.0);
  std::vector<int> found(result.data(), result.data() + nFound);
  std::sort(found.begin(), found.end());
  CHECK(found == expectedIndices);
}

TEST_CASE("EigenNeighbourList handles uninitialized state and invalid inputs",
          "[EigenNeighbourList][entity]")
{
  pe::EigenNeighbourList uninitA;
  pe::EigenNeighbourList uninitB;
  Eigen::ArrayXi uninitBuf;
  CHECK(uninitA == uninitB);
  CHECK_FALSE(uninitA.isInitialized());
  CHECK(uninitA.checkIfCoordinatesAreCurrent(Eigen::VectorXd(0)));
  CHECK_FALSE(uninitA.checkIfCoordinatesAreCurrent(Eigen::VectorXd::Zero(3)));
  CHECK_THROWS_AS(uninitA.resetCoordinates(Eigen::VectorXd::Zero(3)),
                  std::runtime_error);
  CHECK_THROWS_AS(uninitA.getIndicesCloseToCoordinates(Eigen::Vector3d::Zero()),
                  std::runtime_error);
  CHECK_THROWS_AS(uninitA.getIndicesCloseToCoordinates(
                    uninitBuf, Eigen::Vector3d::Zero(), 1.0),
                  std::runtime_error);
  CHECK_THROWS_AS(uninitA.getCentralCoordinatesOfBucket(0),
                  std::invalid_argument);

  const pe::EigenNeighbourList emptyList(
    Eigen::VectorXd(0), pe::Box(1.0, 1.0, 1.0), 2.0, 1.0);
  Eigen::ArrayXi buf;
  SECTION("Invalid cutoffs on empty list throw")
  {
    const double invalidCutoff = GENERATE(0.0, -0.5);
    CAPTURE(invalidCutoff);
    CHECK_THROWS_AS(emptyList.getIndicesCloseToCoordinates(
                      buf, Eigen::Vector3d::Zero(), invalidCutoff),
                    std::invalid_argument);
  }

  const pe::Box normalBox(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
  const pe::EigenNeighbourList normalList(
    Eigen::VectorXd::Zero(3), normalBox, 2.0, 1.0);
  SECTION("Invalid cutoffs on normal list throw")
  {
    const double invalidCutoff =
      GENERATE(0.0, -0.5, std::numeric_limits<double>::infinity());
    CAPTURE(invalidCutoff);
    CHECK_THROWS_AS(normalList.getIndicesCloseToCoordinates(
                      buf, Eigen::Vector3d::Zero(), invalidCutoff),
                    std::invalid_argument);
  }
  CHECK_THROWS_AS(
    normalList.getIndicesCloseToCoordinates(
      buf,
      Eigen::Vector3d(std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0),
      2.0),
    std::invalid_argument);
  CHECK_THROWS_AS(normalList.getHigherIndicesWithinCutoff(
                    buf, Eigen::VectorXd::Zero(3), 0, -1.0),
                  std::invalid_argument);
  // Signed 32-bit int overflow on 3 * source + 2 must be caught cleanly
  CHECK_THROWS_AS(
    normalList.getHigherIndicesWithinCutoff(
      buf, Eigen::VectorXd::Zero(3), std::numeric_limits<int>::max(), 2.0),
    std::invalid_argument);

  // Huge low-density box and small cutoffs coarsen safely without overflow/OOM
  const pe::Box hugeBox(0.0, 1000.0, 0.0, 1000.0, 0.0, 1000.0);
  Eigen::VectorXd sparseCoords(6);
  sparseCoords << 0.25, 0.25, 0.25, 999.75, 999.75, 999.75;
  const pe::EigenNeighbourList coarsenedList(sparseCoords, hugeBox, 0.5, 100.0);
  CHECK(coarsenedList.isInitialized());
  const int nHuge =
    coarsenedList.getHigherIndicesWithinCutoff(buf, sparseCoords, 0, 1.0);
  REQUIRE(nHuge == 1);
  CHECK(buf[0] == 1);

  // Exact boundary recall when 3 * bucketWidth < cutoff due to IEEE-754
  // roundoff
  const pe::Box box10(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
  const double bw = 10.0 / 30.0;
  Eigen::VectorXd boundaryCoords(6);
  boundaryCoords << std::nextafter(bw, 0.0), 0.5, 0.5, 4.0 * bw, 0.5, 0.5;
  const pe::EigenNeighbourList boundaryList(boundaryCoords, box10, 1.0, 3.0);
  const Eigen::ArrayXi cands =
    boundaryList.getIndicesCloseToCoordinates(boundaryCoords.head<3>());
  CHECK((cands == 1).any());

  // Shear direction 2 (z sheared by x) + multi-image unwrapped coordinates
  pe::Box shearDir2Box(-5.0, 5.0, 0.0, 8.0, 1.0, 11.0);
  shearDir2Box.applySimpleShear(1.25, 2);
  Eigen::VectorXd shearedUnwrapped(6);
  shearedUnwrapped << -4.8 + 30.0, 2.0 - 24.0, 1.1 + 3.0 * 1.25 * 10.0 - 20.0,
    -4.6, 2.1, 1.2;
  const pe::EigenNeighbourList shearList2(
    shearedUnwrapped, shearDir2Box, 1.5, 1.5);
  const int nShear =
    shearList2.getHigherIndicesWithinCutoff(buf, shearedUnwrapped, 0, 1.5);
  Eigen::Vector3d expectedDiff =
    shearedUnwrapped.head<3>() - shearedUnwrapped.tail<3>();
  shearDir2Box.handlePBC(expectedDiff);
  if (expectedDiff.norm() < 1.5) {
    REQUIRE(nShear == 1);
    CHECK(buf[0] == 1);
  }

  // MCUniverseGenerator: configuring MaxDistanceProvider before addStrands and
  // rescaling box via removeSolubleFraction must not crash or leave stale
  // neighbour list box
  pylimer_tools::utils::MCUniverseGenerator mcGen(6.0, 6.0, 6.0);
  mcGen.setSeed(12345);
  REQUIRE_NOTHROW(mcGen.useLinearMaxDistance(3.0));
  REQUIRE_NOTHROW(mcGen.addCrosslinkers(30, 4, 2));
  REQUIRE_NOTHROW(mcGen.addSolventChains(10, 5, 3));
  REQUIRE_NOTHROW(mcGen.addStrands(55, std::vector<int>(55, 5), 1));
  REQUIRE_NOTHROW(mcGen.linkStrandsToConversion(0.85));
  REQUIRE_NOTHROW(mcGen.removeSolubleFraction(true));
  REQUIRE_NOTHROW(mcGen.addStrands(5, std::vector<int>(5, 5), 1));
  REQUIRE_NOTHROW(mcGen.linkStrandsToConversion(0.9));
}

TEST_CASE(
  "EigenNeighbourList handles extreme shear and general triclinic boxes",
  "[EigenNeighbourList][entity]")
{
  const pe::Box extremeShear =
    pe::Box(10.0, 10.0, 10.0).withSimpleShear(5.0, pe::ShearPlane::XY);
  const pe::Box triclinic(0.0, 9.0, 0.0, 11.0, 0.0, 8.0, 4.2, -3.1, 2.7);
  const Eigen::Matrix3d rot =
    Eigen::AngleAxisd(0.55, Eigen::Vector3d(1.0, -1.0, 2.0).normalized())
      .toRotationMatrix();
  const pe::Box rotatedTri = triclinic.deformedBy(rot);

  const int numAtoms = 40;
  Eigen::VectorXd coords(3 * numAtoms);
  for (int i = 0; i < numAtoms; ++i) {
    coords[3 * i + 0] = std::fmod(3.71 * i + 0.3, 18.0) - 4.0;
    coords[3 * i + 1] = std::fmod(2.47 * i + 1.1, 16.0) - 3.0;
    coords[3 * i + 2] = std::fmod(4.13 * i + 0.7, 14.0) - 2.0;
  }

  const std::array<pe::Box, 3> boxes = { extremeShear, triclinic, rotatedTri };
  const int boxIdx = GENERATE(0, 1, 2);
  const double cutoff = GENERATE(1.5, 2.1, 3.0);
  CAPTURE(boxIdx, cutoff);
  const pe::Box& testBox = boxes[static_cast<size_t>(boxIdx)];
  const pe::EigenNeighbourList nl(coords, testBox, cutoff, 1.0);
  Eigen::ArrayXi buf(8);
  for (int i = 0; i < numAtoms; ++i) {
    const Eigen::Vector3d query = coords.segment<3>(3 * i);
    const int nHigher = nl.getHigherIndicesWithinCutoff(buf, coords, i, cutoff);
    std::vector<int> actual(buf.data(), buf.data() + nHigher);
    std::sort(actual.begin(), actual.end());

    std::vector<int> expected;
    for (int j = i + 1; j < numAtoms; ++j) {
      Eigen::Vector3d diff = query - coords.segment<3>(3 * j);
      testBox.handlePBC(diff);
      if (diff.norm() < cutoff) {
        expected.push_back(j);
      }
    }
    CHECK_THAT(actual, Catch::Matchers::RangeEquals(expected));
  }
}

TEST_CASE("EigenNeighbourList parallel binning preserves sorted buckets and "
          "exact recall",
          "[EigenNeighbourList][entity]")
{
  const int numAtoms = 12000;
  Eigen::VectorXd coords(3 * numAtoms);
  std::mt19937 rng(424242);
  std::uniform_real_distribution<double> dist(-2.0, 22.0);
  for (int i = 0; i < numAtoms; ++i) {
    coords[3 * i + 0] = dist(rng);
    coords[3 * i + 1] = dist(rng);
    coords[3 * i + 2] = dist(rng);
  }

  const pe::Box orthoBox(0.0, 18.0, 0.0, 18.0, 0.0, 18.0);
  const pe::Box shearedBox = pe::Box(0.0, 18.0, 0.0, 18.0, 0.0, 18.0)
                               .withSimpleShear(0.65, pe::ShearPlane::XY);
  const pe::Box triclinicBox(0.0, 16.0, 0.0, 17.0, 0.0, 15.0, 3.2, -2.1, 1.8);

  const std::array<pe::Box, 3> boxes = { orthoBox, shearedBox, triclinicBox };
  const int boxIdx = GENERATE(0, 1, 2);
  CAPTURE(boxIdx);
  const pe::Box& testBox = boxes[static_cast<size_t>(boxIdx)];
  const double cutoff = 1.2;

  pe::EigenNeighbourList nl(coords, testBox, cutoff, 1.0);
  CHECK(nl.checkIfCoordinatesAreCurrent(coords));
  CHECK(nl.getNumBinnedCoordinates() == numAtoms);

  // Check read-only CSR accessors and strictly increasing order in every bucket
  const std::span<const int> flat = nl.getFlatBuckets();
  const std::span<const size_t> offsets = nl.getBucketOffsets();
  const Eigen::Array3li nB = nl.getNrOfBuckets();
  const size_t totalBuckets = nl.getTotalNrOfBuckets();
  REQUIRE(totalBuckets == static_cast<size_t>(nB[0] * nB[1] * nB[2]));
  REQUIRE(offsets.size() == totalBuckets + 1);
  REQUIRE(offsets[0] == 0);
  REQUIRE(offsets[totalBuckets] == static_cast<size_t>(numAtoms));
  REQUIRE(flat.size() == static_cast<size_t>(numAtoms));

  for (size_t b = 0; b < totalBuckets; ++b) {
    const std::span<const int> contents = nl.getBucketContents(b);
    for (size_t k = 1; k < contents.size(); ++k) {
      REQUIRE(contents[k] > contents[k - 1]);
    }
  }

  // Sampled exact neighbour recall verification
  Eigen::ArrayXi buf(64);
  for (int i = 0; i < numAtoms; i += 250) {
    const int nHigher = nl.getHigherIndicesWithinCutoff(buf, coords, i, cutoff);
    std::vector<int> actual(buf.data(), buf.data() + nHigher);
    std::sort(actual.begin(), actual.end());

    const Eigen::Vector3d posI = coords.segment<3>(3 * i);
    std::vector<int> expected;
    for (int j = i + 1; j < numAtoms; ++j) {
      Eigen::Vector3d diff = posI - coords.segment<3>(3 * j);
      testBox.handlePBC(diff);
      if (diff.squaredNorm() < cutoff * cutoff) {
        expected.push_back(j);
      }
    }
    CHECK_THAT(actual, Catch::Matchers::RangeEquals(expected));
  }

  // Re-bin with shifted coordinates to verify resetCoordinates parallel path
  coords.array() += 0.37;
  nl.resetCoordinates(coords);
  CHECK(nl.checkIfCoordinatesAreCurrent(coords));
}

TEST_CASE(
  "EigenNeighbourList scales bucket limit and handles high-bucket-count "
  "parallel binning",
  "[EigenNeighbourList][entity]")
{
  const int numAtoms = 9000;
  Eigen::VectorXd coords(3 * numAtoms);
  std::mt19937 rng(98765);
  std::uniform_real_distribution<double> dist(0.0, 100.0);
  for (int i = 0; i < numAtoms * 3; ++i) {
    coords[i] = dist(rng);
  }

  // 125^3 = 1,953,125 buckets -> exercises Tier 2 when OpenMP threads >= 3
  const pe::Box largeBox(0.0, 100.0, 0.0, 100.0, 0.0, 100.0);
  const double cutoff = 1.0;
  const double scalingFactor = 1.25;
  pe::EigenNeighbourList nl(coords, largeBox, cutoff, scalingFactor);
  CHECK(nl.isInitialized());
  CHECK(nl.getTotalNrOfBuckets() <= 2000000);
  CHECK(nl.checkIfCoordinatesAreCurrent(coords));

  const size_t totalBuckets = nl.getTotalNrOfBuckets();
  for (size_t b = 0; b < totalBuckets; ++b) {
    const std::span<const int> contents = nl.getBucketContents(b);
    for (size_t k = 1; k < contents.size(); ++k) {
      REQUIRE(contents[k] > contents[k - 1]);
    }
  }

  Eigen::ArrayXi buf(64);
  for (int i = 0; i < numAtoms; i += 900) {
    const int nHigher = nl.getHigherIndicesWithinCutoff(buf, coords, i, cutoff);
    std::vector<int> actual(buf.data(), buf.data() + nHigher);
    std::sort(actual.begin(), actual.end());

    const Eigen::Vector3d posI = coords.segment<3>(3 * i);
    std::vector<int> expected;
    for (int j = i + 1; j < numAtoms; ++j) {
      Eigen::Vector3d diff = posI - coords.segment<3>(3 * j);
      largeBox.handlePBC(diff);
      if (diff.squaredNorm() < cutoff * cutoff) {
        expected.push_back(j);
      }
    }
    CHECK_THAT(actual, Catch::Matchers::RangeEquals(expected));
  }
}
