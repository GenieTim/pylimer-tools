#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/EigenNeighbourList.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/utils/MCUniverseGenerator.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
extern "C"
{
#include <igraph/igraph.h>
}

namespace pe = pylimer_tools::entities;

TEST_CASE("Random coordinates EigenNeighbourList",
          "[entity][EigenNeighbourList][long]")
{
  std::cout << "Running test \"Random coordinates EigenNeighbourList\""
            << std::endl;
  int numAtoms = 8300;
  Eigen::VectorXd coordinates = Eigen::VectorXd::Random(numAtoms * 3) * 100.;
  pe::Box box = pe::Box(14, 14, 14);
  pe::EigenNeighbourList neighbourList =
    pe::EigenNeighbourList(coordinates, box, 1.0, 1.0);
  CHECK(neighbourList == neighbourList);
  double cutoff = 1.0;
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
  std::cout << "Running test \"Manually accurate EigenNeighbourList\""
            << std::endl;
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

  Eigen::ArrayXi neighbours = neighbourList.getIndicesCloseToCoordinates(
    coordinates.segment(3 * universe.getIdxByAtomId(2), 3), 1.0);
  CHECK(neighbours.size() == 3);
  neighbours = neighbourList.getIndicesCloseToCoordinates(
    coordinates.segment(3 * universe.getIdxByAtomId(2), 3), 2.0);
  CHECK(neighbours.size() == 4);
  // neighbours = neighbourList.getIndicesCloseToCoordinates(
  //   coordinates.segment(3 * universe.getIdxByAtomId(2), 3), 2.0, 1.8);
  // CHECK(neighbours.size() == 0);
  neighbours = neighbourList.getIndicesCloseToCoordinates(
    coordinates.segment(3 * universe.getIdxByAtomId(1), 3), 2.0);
  CHECK(neighbours.size() == 3);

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
  Eigen::Vector3d zeroVec = Eigen::Vector3d(0., 0., 0.);
  indices = neighbourList.getCombinedBucketIndicesForCoordinates(zeroVec, 1.9);
  CHECK(indices.size() == 8);
  indices = neighbourList.getCombinedBucketIndicesForCoordinates(zeroVec, 0.2);
  Eigen::Vector3d oneVec = Eigen::Vector3d(1., 1., 1.);
  CHECK(indices.size() == 8);
  indices = neighbourList.getCombinedBucketIndicesForCoordinates(oneVec, 2.0);
  CHECK(indices.size() == 9 * 3);
  indices = neighbourList.getCombinedBucketIndicesForCoordinates(oneVec, 0.2);
  CHECK(indices.size() == 1);
  CHECK(true);
}

TEST_CASE("EigenNeighbourList Works as intended",
          "[entity][EigenNeighbourList]")
{
  std::cout << "Running test \"EigenNeighbourList Works as intended\""
            << std::endl;
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(3 * 20);
  // one diagonal line of coordinates, breaking outside the box boundaries
  for (int i = 0; i < 20; ++i) {
    coordinates.segment(3 * i, 3) = Eigen::Vector3d(i, i, i);
  }
  pe::Box box = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);

  double distanceBetweenAtoms = std::sqrt(3.);

  pe::EigenNeighbourList neighbourList =
    pe::EigenNeighbourList(coordinates, box, 1.1 * distanceBetweenAtoms);

  Eigen::ArrayXi neighbours;
  for (int i = 0; i < 20; ++i) {
    INFO("Checking neighbours within default distance of atom " << i);
    const int nDefault =
      neighbourList.getIndicesCloseToCoordinates(neighbours,
                                                 coordinates.segment(3 * i, 3),
                                                 1.1 * distanceBetweenAtoms,
                                                 true);

    CHECK(nDefault >= 3);
    // expect one of the neighbours to be itself, one before and one after
    bool foundItself = false;
    bool foundBefore = false;
    bool foundAfter = false;
    for (Eigen::Index j = 0; j < static_cast<Eigen::Index>(nDefault); ++j) {
      foundItself = (neighbours[j] == i) || foundItself;
      foundBefore = (neighbours[j] == ((20 + (i - 1)) % 20)) || foundBefore;
      foundAfter = (neighbours[j] == ((i + 1) % 20)) || foundAfter;
    }
    CHECK(foundItself);
    CHECK(foundBefore);
    CHECK(foundAfter);

    INFO("Checking neighbours within new distance of atom " << i);
    const int nCustom =
      neighbourList.getIndicesCloseToCoordinates(neighbours,
                                                 coordinates.segment(3 * i, 3),
                                                 1.3 * distanceBetweenAtoms,
                                                 false);

    CHECK(nCustom >= 3);
    // expect one of the neighbours to be itself, one before and one after
    foundItself = false;
    foundBefore = false;
    foundAfter = false;
    for (Eigen::Index j = 0; j < static_cast<Eigen::Index>(nCustom); ++j) {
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
    pe::EigenNeighbourList(coordinates, box, M_PI);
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

  for (const double scalingFactor : { 1.0, 1.5, 3.0 }) {
    DYNAMIC_SECTION("scalingFactor = " << scalingFactor)
    {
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
        const int nFound = constList.getIndicesCloseToCoordinates(
          neighbours, query, cutoff, true);

        // Must never return duplicate atom indices on small periodic grids
        std::vector<int> returned(neighbours.data(),
                                  neighbours.data() + nFound);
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
  const pe::Box asymBox(1.0, 11.0, 2.0, 12.0, -3.0, 7.0);
  const int numAtoms = 30;
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(3 * numAtoms);
  for (int i = 0; i < numAtoms; ++i) {
    coordinates[3 * i + 0] = 1.0 + std::fmod(1.73 * i, 10.0);
    coordinates[3 * i + 1] = 2.0 + std::fmod(2.41 * i, 10.0);
    coordinates[3 * i + 2] = -3.0 + std::fmod(3.17 * i, 10.0);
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
  for (const double queryCutoff : { defaultCutoff, 2.7 }) {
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

      const int nHigher = nl.getHigherIndicesWithinCutoff(
        neighbours, coordinates, i, queryCutoff);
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
      CHECK(higherReturned == expectedHigher);
    }
  }
}

TEST_CASE("EigenNeighbourList handles sheared boxes accurately",
          "[EigenNeighbourList][entity]")
{
  for (const std::pair<double, int> shearSpec :
       { std::make_pair(0.5, 0), std::make_pair(-0.8, 1) }) {
    pe::Box shearedBox(1.0, 11.0, -2.0, 8.0, 0.0, 10.0);
    shearedBox.applySimpleShear(shearSpec.first, shearSpec.second);

    const int numAtoms = 45;
    Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(3 * numAtoms);
    for (int i = 0; i < numAtoms; ++i) {
      coordinates[3 * i + 0] = 1.0 + std::fmod(1.37 * i, 10.0);
      coordinates[3 * i + 1] = -2.0 + std::fmod(2.19 * i, 10.0);
      coordinates[3 * i + 2] = std::fmod(2.83 * i, 10.0);
    }

    const double defaultCutoff = 2.0;
    const pe::EigenNeighbourList nl(
      coordinates, shearedBox, defaultCutoff, 1.0);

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
    for (const double queryCutoff : { defaultCutoff, 2.6 }) {
      for (int i = 0; i < numAtoms; ++i) {
        const Eigen::Vector3d query = coordinates.segment<3>(3 * i);
        const int nFound =
          nl.getIndicesCloseToCoordinates(neighbours, query, queryCutoff);
        std::vector<int> returned(neighbours.data(),
                                  neighbours.data() + nFound);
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

        const int nHigher = nl.getHigherIndicesWithinCutoff(
          neighbours, coordinates, i, queryCutoff);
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
        CHECK(higherReturned == expectedHigher);
      }
    }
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

  const int n0 = nl.getHigherIndicesWithinCutoff(result, coords, 0, 2.0);
  std::vector<int> found0(result.data(), result.data() + n0);
  std::sort(found0.begin(), found0.end());
  // Atom 2 is at exact distance 2.0, so strict < excludes it.
  CHECK(found0 == std::vector<int>{ 1, 3, 4 });

  // From atom 3: only higher index is 4, PBC dist between (9,0,0) and (0.5,0,0)
  // is 1.5 < 2.0
  const int n3 = nl.getHigherIndicesWithinCutoff(result, coords, 3, 2.0);
  std::vector<int> found3(result.data(), result.data() + n3);
  CHECK(found3 == std::vector<int>{ 4 });

  // From atom 4: no higher indices exist
  const int n4 = nl.getHigherIndicesWithinCutoff(result, coords, 4, 2.0);
  CHECK(n4 == 0);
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
  CHECK_THROWS_AS(
    emptyList.getIndicesCloseToCoordinates(buf, Eigen::Vector3d::Zero(), 0.0),
    std::invalid_argument);
  CHECK_THROWS_AS(
    emptyList.getIndicesCloseToCoordinates(buf, Eigen::Vector3d::Zero(), -0.5),
    std::invalid_argument);

  const pe::Box normalBox(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
  const pe::EigenNeighbourList normalList(
    Eigen::VectorXd::Zero(3), normalBox, 2.0, 1.0);
  CHECK_THROWS_AS(
    normalList.getIndicesCloseToCoordinates(buf, Eigen::Vector3d::Zero(), 0.0),
    std::invalid_argument);
  CHECK_THROWS_AS(
    normalList.getIndicesCloseToCoordinates(
      buf, Eigen::Vector3d::Zero(), std::numeric_limits<double>::infinity()),
    std::invalid_argument);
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

  for (const pe::Box& testBox : { extremeShear, triclinic, rotatedTri }) {
    const double cutoff = 2.1;
    const pe::EigenNeighbourList nl(coords, testBox, cutoff, 1.0);
    Eigen::ArrayXi buf(8);
    for (int i = 0; i < numAtoms; ++i) {
      const Eigen::Vector3d query = coords.segment<3>(3 * i);
      const int nHigher =
        nl.getHigherIndicesWithinCutoff(buf, coords, i, cutoff);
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
      CHECK(actual == expected);
    }
  }
}
