#include "../../src/pylimer_tools_cpp/calc/UniverseStats.h"
#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/Molecule.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/io/CompressedStream.h"
#include "../../src/pylimer_tools_cpp/io/DataFileWriter.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_vector.hpp>
#include <filesystem>
#include <iostream>
#include <string>
#include <tuple>

namespace pe = pylimer_tools::entities;
namespace pu = pylimer_tools::utils;

TEST_CASE("UniverseSequence can be used", "[entity][UniverseSequence]")
{
  std::cout << "Running test \"UniverseSequence can be used\"" << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  REQUIRE(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  REQUIRE(std::filesystem::exists(suspectedPath));

  SECTION("Reading from dump file works")
  {
    universeSeq.initializeFromDumpFile(
      suspectedPath + "/lammps_data_file_small.out",
      suspectedPath + "/lammps_dump_small.lammpstrj");
    REQUIRE(universeSeq.getLength() == 1);
    REQUIRE_THROWS(universeSeq.atIndex(1));
    REQUIRE(universeSeq.atIndex(0).getNrOfAtoms() == 12);
    REQUIRE(universeSeq.atIndex(0).getNrOfBonds() == 5);
    REQUIRE(universeSeq.atIndex(0).getTimestep() == 70764);
    REQUIRE(universeSeq.atIndex(0).getMasses().at(1) == 1.0);
    std::vector<pe::Universe> universes = universeSeq.getAll();
    REQUIRE(universes.size() == 1);
  }

  SECTION("Reading from data files works")
  {
    universeSeq.initializeFromDataSequence(
      { { suspectedPath + "/lammps_data_file.out" } });
    REQUIRE(universeSeq.getLength() == 1);

    pe::Universe universe = universeSeq.atIndex(0);

    REQUIRE(universe.getNrOfAtoms() == 3000);
    REQUIRE(universe.getNrOfBonds() == 2900);

    pe::Atom atom1695 = universe.getAtom(1695);
    CHECK(atom1695.getProperty("vx") == Catch::Approx(1.6776911155131486));
    CHECK(atom1695.getProperty("vy") == Catch::Approx(-1.4719491031793053));
    CHECK_THAT(atom1695.getProperty("vz"),
               Catch::Matchers::WithinAbs(0., 1e-10));
    CHECK(pylimer_tools::calc::computeTemperature(universe, 2) ==
          Catch::Approx(4.1503370363));
  }

  SECTION("Empty or broken dump files throw")
  {
    const std::string badDumpFile =
      GENERATE(as<std::string>{},
               "/empty_file.txt",
               "/lammps_dump_small_broken_box.lammpstrj");
    CAPTURE(badDumpFile);
    universeSeq.initializeFromDumpFile(suspectedPath +
                                         "/lammps_data_file_small.out",
                                       suspectedPath + badDumpFile);
    REQUIRE_THROWS(universeSeq.next());
  }

  SECTION("Missing box is augmented")
  {
    universeSeq.initializeFromDumpFile(
      suspectedPath + "/lammps_data_file_small.out",
      suspectedPath + "/lammps_dump_small_no_box.lammpstrj");
    pe::Universe universe = universeSeq.atIndex(0);
    REQUIRE(universe.getBox().getLx() ==
            3.2182950030000001e+01 + 3.2182950030000001e+01);
  }

  SECTION("Unwrapped atoms are read too")
  {
    universeSeq.initializeFromDumpFile(
      suspectedPath + "/lammps_data_file_small.out",
      suspectedPath + "/lammps_dump_small_unwrapped.lammpstrj");
    pe::Universe universe = universeSeq.atIndex(0);
    REQUIRE(universe.getNrOfAtoms() == 12);
  }

  SECTION("Angles are read, too")
  {
    universeSeq.initializeFromDataSequence(
      { { suspectedPath + "/lammps_data_file_small_wangles.out" } });
    REQUIRE(universeSeq.getLength() == 1);
    pe::Universe universe = universeSeq.next();
    REQUIRE(universe.getNrOfAngles() == 1);
  }

  SECTION("MSD computation works")
  {
    universeSeq.initializeFromDumpFile(
      suspectedPath + "/lammps_data_file_small.out",
      suspectedPath + "/lammps_dump_small_3step.lammpstrj");
    REQUIRE(universeSeq.getLength() == 3);
    std::vector<long int> atomIds = { 10000, 20000, 30000 };
    std::unordered_map<long int, double> msdForAtoms =
      universeSeq.computeMsdForAtoms(atomIds, 1, true);
    REQUIRE(msdForAtoms[1] == Catch::Approx(0.2364648387));
    // std::cout << "MSD computation works." << std::endl;
  }

  SECTION("Ree computation works")
  {
    universeSeq.initializeFromDumpFile(
      suspectedPath + "/lammps_data_file_small.out",
      suspectedPath + "/lammps_dump_small_3step.lammpstrj");
    REQUIRE(universeSeq.getLength() == 3);
    std::vector<long int> atomIdsFrom = { 10000, 20000, 30000 };
    std::vector<long int> atomIdsTo = { 10000, 20000, 30000 };
    std::unordered_map<long int, double> ree =
      universeSeq.computeDistanceAutocorrelationFromToAtoms(
        atomIdsFrom, atomIdsTo, 1, true);
    for (long int dt = 0; dt < 2; ++dt) {
      CHECK(ree[dt + 1] == 0.0);
    }
    atomIdsFrom = { 70000 };
    atomIdsTo = { 80000 };
    ree = universeSeq.computeDistanceAutocorrelationFromToAtoms(
      atomIdsFrom, atomIdsTo, 1, true);
    pe::Universe universe = universeSeq.atIndex(0);
    pe::Box box = universe.getBox();
    Eigen::Vector3d coords1 =
      universe.getAtom(70000).getUnwrappedCoordinates(box);
    Eigen::Vector3d coords2 =
      universe.getAtom(80000).getUnwrappedCoordinates(box);
    for (long int dt = 0; dt < 2; ++dt) {
      CHECK(ree[dt + 1] == Catch::Approx((coords2 - coords1).squaredNorm()));
    }
    // std::cout << "R_ee computation works." << std::endl;
    atomIdsFrom = { 70000, 80000, 74363, 70000 };
    atomIdsTo = { 80000, 74363, 70000, 90000 };
    for (size_t universe_i = 0; universe_i < universeSeq.getLength();
         universe_i++) {
      // make sure the atoms chosen above have the same coordinates in all
      // universes
      for (size_t atomI = 0; atomI < atomIdsFrom.size(); atomI++) {
        Eigen::Vector3d coordsFrom = universeSeq.atIndex(universe_i)
                                       .getAtom(atomIdsFrom[atomI])
                                       .getUnwrappedCoordinates(box);
        Eigen::Vector3d coordsTo = universeSeq.atIndex(universe_i)
                                     .getAtom(atomIdsTo[atomI])
                                     .getUnwrappedCoordinates(box);
        CHECK(coordsFrom.isApprox(
          universe.getAtom(atomIdsFrom[atomI]).getUnwrappedCoordinates(box)));
        CHECK(coordsTo.isApprox(
          universe.getAtom(atomIdsTo[atomI]).getUnwrappedCoordinates(box)));
      }
    }
    ree = universeSeq.computeDistanceAutocorrelationFromToAtoms(
      atomIdsFrom, atomIdsTo, 1, true);
    for (long int dt = 0; dt < 2; ++dt) {
      double distMean = 0.0;
      for (size_t i = 0; i < atomIdsTo.size(); ++i) {
        coords1 = universe.getAtom(atomIdsFrom[i]).getUnwrappedCoordinates(box);
        coords2 = universe.getAtom(atomIdsTo[i]).getUnwrappedCoordinates(box);
        distMean += (coords2 - coords1).squaredNorm() /
                    static_cast<double>(atomIdsTo.size());
      }
      CHECK(distMean == Catch::Approx(ree[dt + 1]));
    }

    std::cout << "R_ee computation works." << std::endl;
  }

  SECTION("Reading large files is sensibly fast")
  {
    universeSeq.initializeFromDumpFile(
      suspectedPath + "/big_dump_file_data.out",
      suspectedPath + "/big_dump_file.lammpstrj");
    // can be queried "randomly"
    pe::Universe universe = universeSeq.atIndex(10);
    REQUIRE(universe.getNrOfAtoms() == 32);
    REQUIRE(universeSeq.getLength() == 74322);
    // and can be queried again
    universeSeq.forgetAtIndex(10);
    pe::Universe universeAgain = universeSeq.atIndex(10);
    REQUIRE(universeAgain.getNrOfAtoms() == 32);
    REQUIRE(universeAgain.getAtom(1).getX() == universeAgain.getAtom(1).getX());
    // and the last one
    REQUIRE_THROWS(universeSeq.atIndex(74322));
    pe::Universe thirdUniverse = universeSeq.atIndex(74321);
    REQUIRE(thirdUniverse.getNrOfAtoms() == 32);
    REQUIRE(universeAgain.getAtom(1).getX() != thirdUniverse.getAtom(1).getX());
    // and back again
    pe::Universe fourthUniverse = universeSeq.atIndex(9);
    REQUIRE(fourthUniverse.getNrOfAtoms() == 32);
    REQUIRE(fourthUniverse.getAtom(1).getX() !=
            thirdUniverse.getAtom(1).getX());

    SECTION("Random and boundary frame queries")
    {
      const size_t frameIdx =
        static_cast<size_t>(GENERATE(0, 74321, take(5, random(0, 74321))));
      CAPTURE(frameIdx);
      const pe::Universe queried = universeSeq.atIndex(frameIdx);
      REQUIRE(queried.getNrOfAtoms() == 32);
      universeSeq.forgetAtIndex(frameIdx);
      const pe::Universe requeried = universeSeq.atIndex(frameIdx);
      REQUIRE(requeried.getNrOfAtoms() == 32);
      CHECK(queried.getAtom(1).getX() == requeried.getAtom(1).getX());
    }
  }

  // SECTION("Some non-commited large file reading works")
  // {
  //   universeSeq.initializeFromDumpFile(
  //     suspectedPath +
  //     "uncrosslinked_MD_melt_M10000_N79_equil_50M_bs_w_extra_"
  //                     "chain_near_min.out",
  //     suspectedPath + "melt_fene_N_78_rev.lammpstrj");
  //   REQUIRE(universeSeq.getLength() > 8638005/10);
  // }

  // SECTION("Some non-commited large file reading works")
  // {
  //   std::string dataFilePath =
  //     "/Volumes/drHobbies43/doctorate-hobbies-4/simulations/"
  //     "atomistic-simulations/structure/"
  //     "atomistic_melt_pdms_1000_a_43_v_1.structure.out";
  //   std::vector<std::string> dataFileSeq = { dataFilePath };
  //   std::vector<pu::AtomStyle> atomStyle = { pu::AtomStyle::FULL };
  //   universeSeq.setDataFileAtomStyle(atomStyle);
  //   universeSeq.initializeFromDataSequence(dataFileSeq);

  //   REQUIRE_NOTHROW(universeSeq.atIndex(0));
  // }
};

TEST_CASE("Universe sequence can compute things", "[UniverseSequence][entity]")
{
  std::cout << "Running test \"Universe sequence can compute things\""
            << std::endl;

  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  REQUIRE(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  REQUIRE(std::filesystem::exists(suspectedPath));

  SECTION("From data files")
  {
    universeSeq.initializeFromDataSequence(
      { suspectedPath + "/structure/network_100_a_46.structure.out",
        suspectedPath + "/structure/network_100_a_46.structure.out" });

    std::unordered_map<long int, double> msdRes =
      universeSeq.computeMsdForAtoms({ 1 }, 1, true);
    CHECK(msdRes.size() == 1);
    CHECK(msdRes.at(1) == 0.);

    // Verify non-zero MSD on data files when only selected atom moves while
    // vertex 0 moves differently
    const std::string dataStep0 = suspectedPath + "/tmp_msd_step0.data";
    const std::string dataStep1 = suspectedPath + "/tmp_msd_step1.data";
    const std::string dataStep2 = suspectedPath + "/tmp_msd_step2.data";
    auto writeTwoAtomData =
      [](const std::string& path, const double xAtom1, const double xAtom2) {
        pe::Universe u(20.0, 20.0, 20.0);
        u.addAtoms({ 1, 2 },
                   { 1, 1 },
                   { xAtom1, xAtom2 },
                   { 0., 0. },
                   { 0., 0. },
                   { 0, 0 },
                   { 0, 0 },
                   { 0, 0 });
        u.setMassForType(1, 1.0);
        pylimer_tools::utils::DataFileWriter writer(u);
        writer.writeToFile(path);
      };
    writeTwoAtomData(dataStep0, 0.0, 1.0);
    writeTwoAtomData(dataStep1, 9.0, 3.0);
    writeTwoAtomData(dataStep2, 18.0, 5.0);

    pe::UniverseSequence movingDataSeq;
    movingDataSeq.initializeFromDataSequence(
      { dataStep0, dataStep1, dataStep2 });
    const std::unordered_map<long int, double> msdAtom2 =
      movingDataSeq.computeMsdForAtoms({ 2 }, 3, true);
    REQUIRE(msdAtom2.size() == 2);
    CHECK(msdAtom2.at(1) == Catch::Approx(4.0));
    CHECK(msdAtom2.at(2) == Catch::Approx(16.0));

    std::filesystem::remove(dataStep0);
    std::filesystem::remove(dataStep1);
    std::filesystem::remove(dataStep2);
  }

  SECTION("From dump files")
  {
    universeSeq.initializeFromDumpFile(
      suspectedPath + "/lammps_data_file_small.out",
      suspectedPath + "/lammps_dump_small_3step.lammpstrj");

    std::unordered_map<long int, double> msdRes =
      universeSeq.computeMsdForAtoms({ 90000 }, 1, true);
    CHECK(msdRes.size() == 2);
    CHECK(msdRes.at(1) == 0.);
    CHECK(msdRes.at(2) == 0.);

    std::unordered_map<long int, double> msdRes2 =
      universeSeq.computeMsdForAtomProperties(
        { 90000 }, "xsu", "ysu", "zsu", 1, true);
    CHECK(msdRes2.size() == 2);
    CHECK(msdRes2.at(1) == 0.);
    CHECK(msdRes2.at(2) == 0.);

    std::vector<Eigen::Vector3d> fromTo =
      universeSeq.computeVectorFromToAtoms({ 90000 }, { 80000 });
    CHECK(fromTo.size() == 3);

    std::vector<double> fromToDistance =
      universeSeq.computeDistanceFromToAtoms({ 90000 }, { 80000 });
    CHECK(fromToDistance.size() == 3);
    CHECK_THAT(fromToDistance[0],
               Catch::Matchers::WithinAbs(fromTo[0].norm(), 1e-7));
    CHECK_THAT(fromToDistance[1],
               Catch::Matchers::WithinAbs(fromTo[1].norm(), 1e-7));
  }

  SECTION("Max tau parameter limits computed time lags")
  {
    universeSeq.initializeFromDumpFile(
      suspectedPath + "/lammps_data_file_small.out",
      suspectedPath + "/lammps_dump_small_3step.lammpstrj");

    int maxTau = 0;
    size_t expectedSize = 0;
    std::tie(maxTau, expectedSize) =
      GENERATE(table<int, size_t>({ { 1, 1 }, { -1, 2 }, { 0, 0 } }));
    CAPTURE(maxTau);

    const std::unordered_map<long int, double> msdRes =
      universeSeq.computeMsdForAtoms({ 90000 }, 1, true, maxTau);
    CHECK(msdRes.size() == expectedSize);
    for (size_t tau = 1; tau <= expectedSize; ++tau) {
      CHECK(msdRes.find(static_cast<long int>(tau)) != msdRes.end());
    }
    if (expectedSize < 2) {
      CHECK(msdRes.find(2) == msdRes.end());
    }

    // Test with computeMsdForAtomProperties as well
    const std::unordered_map<long int, double> msdProps =
      universeSeq.computeMsdForAtomProperties(
        { 90000 }, "xsu", "ysu", "zsu", 1, true, maxTau);
    CHECK(msdProps.size() == expectedSize);
  }

  SECTION("Shared BondGraph across frames with CoW and reduceMemory streaming "
          "equivalence")
  {
    const std::filesystem::path dataPath =
      std::filesystem::temp_directory_path() /
      "pylimer_seq_shared_graph_test.data";
    const std::filesystem::path dumpPath =
      std::filesystem::temp_directory_path() /
      "pylimer_seq_shared_graph_test.lammpstrj";

    struct Cleanup
    {
      std::filesystem::path p1;
      std::filesystem::path p2;
      ~Cleanup()
      {
        std::error_code ec;
        std::filesystem::remove(p1, ec);
        std::filesystem::remove(p2, ec);
      }
    } cleanup{ dataPath, dumpPath };

    {
      std::ofstream out(dataPath, std::ios::binary | std::ios::trunc);
      out << "Shared graph test\n"
          << "4 atoms\n3 bonds\n1 atom types\n1 bond types\n"
          << "0.0 20.0 xlo xhi\n0.0 20.0 ylo yhi\n0.0 20.0 zlo zhi\n\n"
          << "Masses\n\n1 1.0\n\n"
          << "Atoms # bond\n\n"
          << "1 1 1 0.0 0.0 0.0 0 0 0\n"
          << "2 1 1 1.0 0.0 0.0 0 0 0\n"
          << "3 1 1 2.0 0.0 0.0 0 0 0\n"
          << "4 1 1 3.0 0.0 0.0 0 0 0\n\n"
          << "Bonds\n\n"
          << "1 1 1 2\n2 1 2 3\n3 1 3 4\n";
    }
    {
      std::ofstream out(dumpPath, std::ios::binary | std::ios::trunc);
      // 7 frames (> 4 so reduceMemory=false exercises OpenMP path)
      // Frame 5 has only a subset of atoms (1, 2) to test subset BondGraph
      for (size_t f = 0; f < 6; ++f) {
        out << "ITEM: TIMESTEP\n"
            << (f * 10) << "\nITEM: NUMBER OF ATOMS\n4\n"
            << "ITEM: BOX BOUNDS pp pp pp\n0.0 20.0\n0.0 20.0\n0.0 20.0\n"
            << "ITEM: ATOMS id type x y z ix iy iz\n";
        for (int a = 1; a <= 4; ++a) {
          const double xVal =
            static_cast<double>(a - 1) + static_cast<double>(f) * 0.5;
          out << a << " 1 " << xVal << " 0.0 0.0 0 0 0\n";
        }
      }
      // Frame 6: subset of 2 atoms (for shared vs non-shared graph test)
      out << "ITEM: TIMESTEP\n60\nITEM: NUMBER OF ATOMS\n2\n"
          << "ITEM: BOX BOUNDS pp pp pp\n0.0 20.0\n0.0 20.0\n0.0 20.0\n"
          << "ITEM: ATOMS id type x y z ix iy iz\n"
          << "1 1 3.0 0.0 0.0 0 0 0\n"
          << "2 1 4.0 0.0 0.0 0 0 0\n";
    }

    pe::UniverseSequence seq;
    seq.initializeFromDumpFile(dataPath.string(), dumpPath.string());
    REQUIRE(seq.getLength() == 7);

    const pe::Universe u0 = seq.atIndex(0);
    pe::Universe u1 = seq.atIndex(1);
    const pe::Universe u6 = seq.atIndex(6);

    // Frames matching initial atom IDs share the exact same BondGraph
    CHECK(u0.sharedGraph() == u1.sharedGraph());
    CHECK(u0.getNrOfBonds() == 3);
    CHECK(u1.getNrOfBonds() == 3);
    // Subset frame has its own BondGraph with only bonds between surviving
    // atoms
    CHECK(u0.sharedGraph() != u6.sharedGraph());
    CHECK(u6.getNrOfBonds() == 1);

    // Mutating u1 triggers CoW on BondGraph without affecting u0
    u1.addBonds(std::vector<pe::AtomId>{ 1 }, std::vector<pe::AtomId>{ 4 });
    CHECK(u0.sharedGraph() != u1.sharedGraph());
    CHECK(u0.getNrOfBonds() == 3);
    CHECK(u1.getNrOfBonds() == 4);

    // Compare reduceMemory=false vs reduceMemory=true on 6 full frames
    const std::filesystem::path dump6Path =
      std::filesystem::temp_directory_path() /
      "pylimer_seq_stream_eq_test.lammpstrj";
    struct CleanupOne
    {
      std::filesystem::path p;
      ~CleanupOne()
      {
        std::error_code ec;
        std::filesystem::remove(p, ec);
      }
    } cleanup6{ dump6Path };
    {
      std::ofstream out(dump6Path, std::ios::binary | std::ios::trunc);
      for (size_t f = 0; f < 6; ++f) {
        out << "ITEM: TIMESTEP\n"
            << (f * 10) << "\nITEM: NUMBER OF ATOMS\n4\n"
            << "ITEM: BOX BOUNDS pp pp pp\n0.0 20.0\n0.0 20.0\n0.0 20.0\n"
            << "ITEM: ATOMS id type x y z ix iy iz\n";
        for (int a = 1; a <= 4; ++a) {
          const double xVal =
            static_cast<double>(a - 1) * (1.0 + 0.1 * static_cast<double>(f)) +
            static_cast<double>(f) * 0.5;
          out << a << " 1 " << xVal << " 0.0 0.0 0 0 0\n";
        }
      }
    }

    pe::UniverseSequence streamSeq;
    streamSeq.initializeFromDumpFile(dataPath.string(), dump6Path.string());
    REQUIRE(streamSeq.getLength() == 6);

    const std::vector<double> dFast =
      streamSeq.computeDistanceFromToAtoms({ 1 }, { 4 }, false);
    const std::vector<double> dMem =
      streamSeq.computeDistanceFromToAtoms({ 1 }, { 4 }, true);
    REQUIRE(dFast.size() == 6);
    REQUIRE(dMem.size() == 6);
    for (size_t i = 0; i < 6; ++i) {
      CHECK(dFast[i] == Catch::Approx(dMem[i]));
    }

    const std::vector<Eigen::Vector3d> vFast =
      streamSeq.computeVectorFromToAtoms({ 1 }, { 4 }, false);
    const std::vector<Eigen::Vector3d> vMem =
      streamSeq.computeVectorFromToAtoms({ 1 }, { 4 }, true);
    REQUIRE(vFast.size() == 6);
    REQUIRE(vMem.size() == 6);
    for (size_t i = 0; i < 6; ++i) {
      CHECK(vFast[i].isApprox(vMem[i], 1e-12));
    }

    const std::unordered_map<long int, double> msdFast =
      streamSeq.computeMsdForAtoms({ 1, 4 }, 3, false, -1);
    const std::unordered_map<long int, double> msdMem =
      streamSeq.computeMsdForAtoms({ 1, 4 }, 3, true, -1);
    REQUIRE(msdFast.size() == msdMem.size());
    for (const std::pair<const long int, double>& kv : msdFast) {
      CHECK(kv.second == Catch::Approx(msdMem.at(kv.first)));
    }

    const std::unordered_map<long int, double> msdPropFast =
      streamSeq.computeMsdForAtomProperties(
        { 1, 4 }, "x", "y", "z", 3, false, -1);
    const std::unordered_map<long int, double> msdPropMem =
      streamSeq.computeMsdForAtomProperties(
        { 1, 4 }, "x", "y", "z", 3, true, -1);
    REQUIRE(msdPropFast.size() == msdPropMem.size());
    for (const std::pair<const long int, double>& kv : msdPropFast) {
      CHECK(kv.second == Catch::Approx(msdPropMem.at(kv.first)));
    }

    const std::unordered_map<long int, double> acfFast =
      streamSeq.computeDistanceAutocorrelationFromToAtoms(
        { 1 }, { 4 }, 3, false);
    const std::unordered_map<long int, double> acfMem =
      streamSeq.computeDistanceAutocorrelationFromToAtoms(
        { 1 }, { 4 }, 3, true);
    REQUIRE(acfFast.size() == acfMem.size());
    for (const std::pair<const long int, double>& kv : acfFast) {
      CHECK(kv.second == Catch::Approx(acfMem.at(kv.first)));
    }
  }
}

#if defined(PYLIMER_HAS_ZLIB) || defined(PYLIMER_HAS_ZSTD)
namespace {
void
checkCompressedUniverseSequence(const std::string& ext,
                                const pu::CompressionFormat fmt)
{
  const std::filesystem::path tmpDir =
    std::filesystem::temp_directory_path() / ("pylimer_seq_compressed_" + ext);
  std::filesystem::remove_all(tmpDir);
  std::filesystem::create_directories(tmpDir);

  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2, 3, 4 },
             { 1, 1, 1, 1 },
             { 0.0, 1.0, 2.0, 3.0 },
             { 0.0, 0.0, 0.0, 0.0 },
             { 0.0, 0.0, 0.0, 0.0 },
             { 0, 0, 0, 0 },
             { 0, 0, 0, 0 },
             { 0, 0, 0, 0 });
  u.addBonds({ 1, 2, 3 }, { 2, 3, 4 });

  const std::filesystem::path dataPath = tmpDir / ("init.data." + ext);
  pu::DataFileWriter writer(u);
  writer.writeToFile(dataPath.string());

  std::string dumpContent;
  for (int f = 0; f < 6; ++f) {
    dumpContent += "ITEM: TIMESTEP\n" + std::to_string(f * 10) +
                   "\nITEM: NUMBER OF ATOMS\n4\n"
                   "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
                   "ITEM: ATOMS id type x y z ix iy iz\n";
    for (int a = 1; a <= 4; ++a) {
      const double xVal =
        static_cast<double>(a - 1) + static_cast<double>(f) * 0.5;
      dumpContent +=
        std::to_string(a) + " 1 " + std::to_string(xVal) + " 0.0 0.0 0 0 0\n";
    }
  }
  const std::filesystem::path dumpPath = tmpDir / ("traj.lammpstrj." + ext);
  {
    pu::CompressedOutputStream out(dumpPath.string(), fmt);
    out.write(dumpContent.data(), dumpContent.size());
    out.close();
  }

  // Data sequence with compressed data files
  pe::UniverseSequence dataSeq;
  dataSeq.initializeFromDataSequence({ dataPath.string(), dataPath.string() });
  REQUIRE(dataSeq.getLength() == 2);
  CHECK(dataSeq.atIndex(0).getNrOfAtoms() == 4);
  CHECK(dataSeq.next().getNrOfBonds() == 3);
  CHECK(dataSeq.next().getNrOfAtoms() == 4);

  // Dump sequence with compressed dump + data file
  pe::UniverseSequence dumpSeq;
  dumpSeq.initializeFromDumpFile(dataPath.string(), dumpPath.string());
  REQUIRE(dumpSeq.getLength() == 6);
  CHECK(dumpSeq.atIndex(0).getTimestep() == 0);
  CHECK(dumpSeq.next().getNrOfAtoms() == 4);
  CHECK(dumpSeq.atIndex(5).getTimestep() == 50);

  const std::vector<double> dists =
    dumpSeq.computeDistanceFromToAtoms({ 1 }, { 4 }, false);
  REQUIRE(dists.size() == 6);
  for (const double d : dists) {
    CHECK(d == Catch::Approx(3.0));
  }

  const std::unordered_map<long int, double> msd =
    dumpSeq.computeMsdForAtoms({ 1, 4 }, 3, false, -1);
  REQUIRE(msd.contains(10));
  CHECK(msd.at(10) == Catch::Approx(0.25));

  std::error_code ec;
  std::filesystem::remove_all(tmpDir, ec);
}
} // namespace

TEST_CASE("UniverseSequence reads compressed data and dump files",
          "[entity][UniverseSequence][compression]")
{
#ifdef PYLIMER_HAS_ZLIB
  SECTION("gzip (.gz)")
  {
    checkCompressedUniverseSequence("gz", pu::CompressionFormat::GZIP);
  }
#endif
#ifdef PYLIMER_HAS_ZSTD
  SECTION("zstd (.zst)")
  {
    checkCompressedUniverseSequence("zst", pu::CompressionFormat::ZSTD);
  }
#endif
}
#endif
