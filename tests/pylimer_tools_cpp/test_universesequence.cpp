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
#include <fstream>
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

namespace {
struct TempDirGuard
{
  std::filesystem::path dir;
  explicit TempDirGuard(const std::string& name)
    : dir(std::filesystem::temp_directory_path() / name)
  {
    std::error_code ec;
    std::filesystem::remove_all(this->dir, ec);
    std::filesystem::create_directories(this->dir);
  }
  ~TempDirGuard()
  {
    std::error_code ec;
    std::filesystem::remove_all(this->dir, ec);
  }
};

void
writeMinimalDataFile(const std::filesystem::path& path,
                     const int nAtoms,
                     const double boxL,
                     const bool withAnglesAndDihedrals = false)
{
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  out << "Minimal test data\n"
      << nAtoms << " atoms\n"
      << (nAtoms > 1 ? nAtoms - 1 : 0) << " bonds\n";
  if (withAnglesAndDihedrals && nAtoms >= 3) {
    out << (nAtoms - 2) << " angles\n";
  }
  if (withAnglesAndDihedrals && nAtoms >= 4) {
    out << (nAtoms - 3) << " dihedrals\n";
  }
  out << "1 atom types\n";
  if (nAtoms > 1) {
    out << "1 bond types\n";
  }
  if (withAnglesAndDihedrals && nAtoms >= 3) {
    out << "1 angle types\n";
  }
  if (withAnglesAndDihedrals && nAtoms >= 4) {
    out << "1 dihedral types\n";
  }
  out << "0.0 " << boxL << " xlo xhi\n"
      << "0.0 " << boxL << " ylo yhi\n"
      << "0.0 " << boxL << " zlo zhi\n\n"
      << "Masses\n\n1 2.0\n\n"
      << "Atoms # full\n\n";
  for (int i = 1; i <= nAtoms; ++i) {
    out << i << " 1 1 0.0 " << static_cast<double>(i - 1) << " 0.0 0.0 0 0 0\n";
  }
  if (nAtoms > 1) {
    out << "\nBonds\n\n";
    for (int i = 1; i < nAtoms; ++i) {
      out << i << " 1 " << i << " " << (i + 1) << "\n";
    }
  }
  if (withAnglesAndDihedrals && nAtoms >= 3) {
    out << "\nAngles\n\n";
    for (int i = 1; i <= nAtoms - 2; ++i) {
      out << i << " 1 " << i << " " << (i + 1) << " " << (i + 2) << "\n";
    }
  }
  if (withAnglesAndDihedrals && nAtoms >= 4) {
    out << "\nDihedrals\n\n";
    for (int i = 1; i <= nAtoms - 3; ++i) {
      out << i << " 1 " << i << " " << (i + 1) << " " << (i + 2) << " "
          << (i + 3) << "\n";
    }
  }
}
} // namespace

TEST_CASE("UniverseSequence temporal unwrapping, validation, metadata, and FFT",
          "[entity][UniverseSequence]")
{
  SECTION("Wrapped dump without image flags unwraps across PBC for MSD")
  {
    const TempDirGuard tmp("pylimer_seq_temporal_unwrap");
    const std::filesystem::path dataPath = tmp.dir / "init.data";
    const std::filesystem::path dumpShort = tmp.dir / "short.lammpstrj";
    const std::filesystem::path dumpLong = tmp.dir / "long.lammpstrj";

    constexpr double boxL = 10.0;
    writeMinimalDataFile(dataPath, 1, boxL);

    // At 2.5 per step in a box of 10, the wrapped position is 0 again at the
    // lags 4 and 8, where the true displacements are 10 and 20.
    auto writeConstantVelocityWrappedDump = [&](const std::filesystem::path& p,
                                                const size_t nFrames) {
      std::ofstream out(p, std::ios::binary | std::ios::trunc);
      for (size_t f = 0; f < nFrames; ++f) {
        const double xTrue = 2.5 * static_cast<double>(f);
        const double xWrapped = std::fmod(xTrue, boxL);
        out << "ITEM: TIMESTEP\n"
            << (f * 10) << "\nITEM: NUMBER OF ATOMS\n1\n"
            << "ITEM: BOX BOUNDS pp pp pp\n0.0 " << boxL << "\n0.0 " << boxL
            << "\n0.0 " << boxL << "\n"
            << "ITEM: ATOMS id type x y z\n"
            << "1 1 " << xWrapped << " 0.0 0.0\n";
      }
    };

    // Short dump (< kFftThreshold): direct path & streaming path
    writeConstantVelocityWrappedDump(dumpShort, 9);
    pe::UniverseSequence shortSeq;
    shortSeq.initializeFromDumpFile(dataPath.string(), dumpShort.string());
    const std::unordered_map<long int, double> msdDirect =
      shortSeq.computeMsdForAtoms({ 1 }, -1, false, -1);
    const std::unordered_map<long int, double> msdStream =
      shortSeq.computeMsdForAtoms({ 1 }, -1, true, -1);
    REQUIRE(msdDirect.at(40) == Catch::Approx(100.0).epsilon(1e-10));
    REQUIRE(msdDirect.at(80) == Catch::Approx(400.0).epsilon(1e-10));
    REQUIRE(msdStream.at(40) == Catch::Approx(100.0).epsilon(1e-10));
    REQUIRE(msdStream.at(80) == Catch::Approx(400.0).epsilon(1e-10));

    // Also test computeMsdForAtomProperties with wrapped "x", "y", "z"
    const std::unordered_map<long int, double> msdPropDirect =
      shortSeq.computeMsdForAtomProperties({ 1 }, "x", "y", "z", -1, false, -1);
    const std::unordered_map<long int, double> msdPropStream =
      shortSeq.computeMsdForAtomProperties({ 1 }, "x", "y", "z", -1, true, -1);
    CHECK(msdPropDirect.at(40) == Catch::Approx(100.0).epsilon(1e-10));
    CHECK(msdPropDirect.at(80) == Catch::Approx(400.0).epsilon(1e-10));
    CHECK(msdPropStream.at(40) == Catch::Approx(100.0).epsilon(1e-10));
    CHECK(msdPropStream.at(80) == Catch::Approx(400.0).epsilon(1e-10));

    // Long dump (>= kFftThreshold): FFT path & streaming path
    writeConstantVelocityWrappedDump(dumpLong, 40);
    pe::UniverseSequence longSeq;
    longSeq.initializeFromDumpFile(dataPath.string(), dumpLong.string());
    const std::unordered_map<long int, double> msdFft =
      longSeq.computeMsdForAtoms({ 1 }, -1, false, -1);
    const std::unordered_map<long int, double> msdLongStream =
      longSeq.computeMsdForAtoms({ 1 }, 40, true, -1);
    CHECK(msdFft.at(40) == Catch::Approx(100.0).epsilon(1e-10));
    CHECK(msdFft.at(80) == Catch::Approx(400.0).epsilon(1e-10));
    CHECK(msdLongStream.at(40) == Catch::Approx(100.0).epsilon(1e-10));
    CHECK(msdLongStream.at(80) == Catch::Approx(400.0).epsilon(1e-10));
  }

  SECTION("Missing id or position columns throw std::runtime_error")
  {
    const TempDirGuard tmp("pylimer_seq_missing_cols");
    const std::filesystem::path dataPath = tmp.dir / "init.data";
    const std::filesystem::path noIdDump = tmp.dir / "no_id.lammpstrj";
    const std::filesystem::path noPosDump = tmp.dir / "no_pos.lammpstrj";
    writeMinimalDataFile(dataPath, 2, 10.0);

    {
      std::ofstream out(noIdDump, std::ios::binary | std::ios::trunc);
      out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
          << "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
          << "ITEM: ATOMS type x y z\n"
          << "1 1.0 2.0 3.0\n1 4.0 5.0 6.0\n";
    }
    {
      std::ofstream out(noPosDump, std::ios::binary | std::ios::trunc);
      out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
          << "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
          << "ITEM: ATOMS id type vx vy vz\n"
          << "1 1 0.1 0.2 0.3\n2 1 0.4 0.5 0.6\n";
    }

    pe::UniverseSequence noIdSeq;
    noIdSeq.initializeFromDumpFile(dataPath.string(), noIdDump.string());
    REQUIRE_THROWS_AS(noIdSeq.atIndex(0), std::runtime_error);
    REQUIRE_THROWS_AS(noIdSeq.computeMsdForAtoms({ 1 }), std::runtime_error);
    REQUIRE_THROWS_AS(noIdSeq.computeMsdForAtomProperties({ 1 }, "x", "y", "z"),
                      std::runtime_error);
    REQUIRE_THROWS_AS(noIdSeq.computeDistanceFromToAtoms({ 1 }, { 2 }),
                      std::runtime_error);
    REQUIRE_THROWS_AS(noIdSeq.computeVectorFromToAtoms({ 1 }, { 2 }),
                      std::runtime_error);
    REQUIRE_THROWS_AS(
      noIdSeq.computeDistanceAutocorrelationFromToAtoms({ 1 }, { 2 }),
      std::runtime_error);

    pe::UniverseSequence noPosSeq;
    noPosSeq.initializeFromDumpFile(dataPath.string(), noPosDump.string());
    REQUIRE_THROWS_AS(noPosSeq.atIndex(0), std::runtime_error);
    REQUIRE_THROWS_AS(noPosSeq.computeMsdForAtoms({ 1 }), std::runtime_error);
    REQUIRE_THROWS_AS(noPosSeq.computeDistanceFromToAtoms({ 1 }, { 2 }),
                      std::runtime_error);
    REQUIRE_THROWS_AS(noPosSeq.computeVectorFromToAtoms({ 1 }, { 2 }),
                      std::runtime_error);
    REQUIRE_THROWS_AS(
      noPosSeq.computeDistanceAutocorrelationFromToAtoms({ 1 }, { 2 }),
      std::runtime_error);
    // Missing property name throws std::runtime_error
    REQUIRE_THROWS_AS(
      noPosSeq.computeMsdForAtomProperties({ 1 }, "nonexistent", "vy", "vz"),
      std::runtime_error);
  }

  SECTION("Timestep resets follow TimestepResetPolicy and keep all frames for "
          "pair vectors/distances")
  {
    const TempDirGuard tmp("pylimer_seq_ts_reset");
    const std::filesystem::path dataPath = tmp.dir / "init.data";
    const std::filesystem::path dumpPath = tmp.dir / "reset.lammpstrj";
    writeMinimalDataFile(dataPath, 2, 20.0);

    const std::vector<long int> ts = { 0, 10, 20, 5, 15, 25 };
    {
      std::ofstream out(dumpPath, std::ios::binary | std::ios::trunc);
      for (size_t f = 0; f < ts.size(); ++f) {
        out << "ITEM: TIMESTEP\n"
            << ts[f] << "\nITEM: NUMBER OF ATOMS\n2\n"
            << "ITEM: BOX BOUNDS pp pp pp\n0.0 20.0\n0.0 20.0\n0.0 20.0\n"
            << "ITEM: ATOMS id type x y z ix iy iz\n"
            << "1 1 0.0 0.0 0.0 0 0 0\n"
            << "2 1 " << (1.0 + static_cast<double>(f)) << " 0.0 0.0 0 0 0\n";
      }
    }

    pe::UniverseSequence seq;
    seq.initializeFromDumpFile(dataPath.string(), dumpPath.string());
    REQUIRE(seq.getLength() == 6);

    // Pair distances and vectors keep ALL 6 frames
    const std::vector<double> dists =
      seq.computeDistanceFromToAtoms({ 1 }, { 2 });
    const std::vector<Eigen::Vector3d> vecs =
      seq.computeVectorFromToAtoms({ 1 }, { 2 });
    REQUIRE(dists.size() == 6);
    REQUIRE(vecs.size() == 6);
    CHECK(dists[0] == Catch::Approx(1.0));
    CHECK(dists[5] == Catch::Approx(6.0));

    // Default THROW raises on MSD and ACF
    REQUIRE_THROWS_AS(seq.computeMsdForAtoms({ 2 }), std::runtime_error);
    REQUIRE_THROWS_AS(seq.computeMsdForAtomProperties({ 2 }, "x", "y", "z"),
                      std::runtime_error);
    REQUIRE_THROWS_AS(
      seq.computeDistanceAutocorrelationFromToAtoms({ 1 }, { 2 }),
      std::runtime_error);

    // USE_AFTER_LAST_RESET uses frames 3, 4, 5 (ts = 5, 15, 25 -> lags 10, 20)
    const std::unordered_map<long int, double> msdAfterReset =
      seq.computeMsdForAtoms(
        { 2 }, -1, false, -1, pe::TimestepResetPolicy::USE_AFTER_LAST_RESET);
    REQUIRE(msdAfterReset.size() == 2);
    CHECK(msdAfterReset.at(10) == Catch::Approx(1.0));
    CHECK(msdAfterReset.at(20) == Catch::Approx(4.0));

    const std::unordered_map<long int, double> acfAfterReset =
      seq.computeDistanceAutocorrelationFromToAtoms(
        { 1 },
        { 2 },
        -1,
        false,
        -1,
        pe::TimestepResetPolicy::USE_AFTER_LAST_RESET);
    REQUIRE(acfAfterReset.size() == 3);
    CHECK(acfAfterReset.at(20) == Catch::Approx(4.0 * 6.0));
  }

  SECTION("Angles, dihedrals, and dump velocities carry over")
  {
    const TempDirGuard tmp("pylimer_seq_carryover");
    const std::filesystem::path dataPath = tmp.dir / "init.data";
    const std::filesystem::path dumpPath = tmp.dir / "vel.lammpstrj";
    writeMinimalDataFile(dataPath, 4, 20.0, true);

    {
      std::ofstream out(dumpPath, std::ios::binary | std::ios::trunc);
      // Frame 0: all 4 atoms -> 2 angles, 1 dihedral
      out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n4\n"
          << "ITEM: BOX BOUNDS pp pp pp\n0.0 20.0\n0.0 20.0\n0.0 20.0\n"
          << "ITEM: ATOMS id type x y z ix iy iz vx vy vz\n"
          << "1 1 0.0 0.0 0.0 0 0 0 1.0 0.0 0.0\n"
          << "2 1 1.0 0.0 0.0 0 0 0 0.0 1.0 0.0\n"
          << "3 1 2.0 0.0 0.0 0 0 0 0.0 0.0 1.0\n"
          << "4 1 3.0 0.0 0.0 0 0 0 -1.0 0.0 0.0\n";
      // Frame 1: subset (atoms 1, 2, 3) -> 1 angle, 0 dihedrals
      out << "ITEM: TIMESTEP\n10\nITEM: NUMBER OF ATOMS\n3\n"
          << "ITEM: BOX BOUNDS pp pp pp\n0.0 20.0\n0.0 20.0\n0.0 20.0\n"
          << "ITEM: ATOMS id type x y z ix iy iz vx vy vz\n"
          << "1 1 0.0 0.0 0.0 0 0 0 2.0 0.0 0.0\n"
          << "2 1 1.0 0.0 0.0 0 0 0 0.0 2.0 0.0\n"
          << "3 1 2.0 0.0 0.0 0 0 0 0.0 0.0 2.0\n";
    }

    pe::UniverseSequence seq;
    seq.initializeFromDumpFile(dataPath.string(), dumpPath.string());
    REQUIRE(seq.getLength() == 2);

    const pe::Universe u0 = seq.atIndex(0);
    CHECK(u0.getNrOfAngles() == 2);
    CHECK(u0.getNrOfDihedralAngles() == 1);
    CHECK(u0.getAtom(1).getProperty("vx") == Catch::Approx(1.0));
    CHECK(u0.getAtom(2).getProperty("vy") == Catch::Approx(1.0));
    CHECK(u0.getAtom(3).getProperty("vz") == Catch::Approx(1.0));
    // Standard columns must NOT be duplicated into extraProps
    CHECK_FALSE(u0.atoms().extraProps.contains("id"));
    CHECK_FALSE(u0.atoms().extraProps.contains("x"));
    CHECK_FALSE(u0.atoms().extraProps.contains("ix"));
    // mass = 2.0, sum(v^2) = 4.0, KE = 0.5 * 2.0 * 4.0 = 4.0
    // T = 4.0 / (1.5 * 4 * 1.0) = 2/3
    CHECK(pylimer_tools::calc::computeTemperature(u0, 3) ==
          Catch::Approx(2.0 / 3.0));

    const pe::Universe u1 = seq.atIndex(1);
    CHECK(u1.getNrOfAngles() == 1);
    CHECK(u1.getNrOfDihedralAngles() == 0);
    CHECK(u1.getAtom(1).getProperty("vx") == Catch::Approx(2.0));
  }

  SECTION("FFT MSD and ACF match direct all-origins to 1e-10 and respect "
          "maxTau")
  {
    const TempDirGuard tmp("pylimer_seq_fft_eq");
    const std::filesystem::path dataPath = tmp.dir / "init.data";
    const std::filesystem::path dumpUniform = tmp.dir / "uniform.lammpstrj";
    const std::filesystem::path dumpNonUniform =
      tmp.dir / "nonuniform.lammpstrj";
    writeMinimalDataFile(dataPath, 4, 100.0);

    constexpr size_t nFrames = 45;
    auto writeTrajectoryDump = [&](const std::filesystem::path& path,
                                   const bool uniform) {
      std::ofstream out(path, std::ios::binary | std::ios::trunc);
      long int ts = 0;
      for (size_t f = 0; f < nFrames; ++f) {
        if (f > 0) {
          ts += uniform ? 5 : ((f % 2 == 0) ? 3 : 7);
        }
        out << "ITEM: TIMESTEP\n"
            << ts << "\nITEM: NUMBER OF ATOMS\n4\n"
            << "ITEM: BOX BOUNDS pp pp pp\n0.0 100.0\n0.0 100.0\n0.0 100.0\n"
            << "ITEM: ATOMS id type x y z ix iy iz\n";
        for (int a = 1; a <= 4; ++a) {
          const double t = static_cast<double>(f);
          const double idD = static_cast<double>(a);
          const double x = 10.0 * idD + 0.3 * t + std::sin(0.2 * t + idD);
          const double y = 5.0 * idD + std::cos(0.15 * t * idD);
          const double z =
            0.1 * t * std::sin(0.3 * idD) + 0.2 * std::cos(0.1 * t);
          out << a << " 1 " << x << " " << y << " " << z << " 0 0 0\n";
        }
      }
    };

    writeTrajectoryDump(dumpUniform, true);
    pe::UniverseSequence seq;
    seq.initializeFromDumpFile(dataPath.string(), dumpUniform.string());
    REQUIRE(seq.getLength() == nFrames);

    // FFT (nrOfOrigins=-1, reduceMemory=false) vs streaming all-origins
    // (nrOfOrigins=nFrames, reduceMemory=true)
    const std::unordered_map<long int, double> msdFft =
      seq.computeMsdForAtoms({ 1, 2, 3, 4 }, -1, false, -1);
    const std::unordered_map<long int, double> msdDirect =
      seq.computeMsdForAtoms(
        { 1, 2, 3, 4 }, static_cast<int>(nFrames), true, -1);
    REQUIRE(msdFft.size() == nFrames - 1);
    REQUIRE(msdFft.size() == msdDirect.size());
    for (const std::pair<const long int, double>& kv : msdFft) {
      CHECK(kv.second == Catch::Approx(msdDirect.at(kv.first)).margin(1e-10));
    }

    // With maxTau filtering
    const std::unordered_map<long int, double> msdFftMaxTau =
      seq.computeMsdForAtoms({ 1, 2, 3, 4 }, -1, false, 50);
    const std::unordered_map<long int, double> msdStreamMaxTau =
      seq.computeMsdForAtoms(
        { 1, 2, 3, 4 }, static_cast<int>(nFrames), true, 50);
    REQUIRE(msdFftMaxTau.size() == 10);
    REQUIRE(msdFftMaxTau.size() == msdStreamMaxTau.size());
    for (const std::pair<const long int, double>& kv : msdFftMaxTau) {
      CHECK(kv.first <= 50);
      CHECK(kv.second ==
            Catch::Approx(msdStreamMaxTau.at(kv.first)).margin(1e-10));
    }

    // ACF FFT vs streaming all-origins
    const std::unordered_map<long int, double> acfFft =
      seq.computeDistanceAutocorrelationFromToAtoms(
        { 1, 2 }, { 3, 4 }, -1, false, -1);
    const std::unordered_map<long int, double> acfDirect =
      seq.computeDistanceAutocorrelationFromToAtoms(
        { 1, 2 }, { 3, 4 }, static_cast<int>(nFrames), true, -1);
    REQUIRE(acfFft.size() == nFrames);
    REQUIRE(acfFft.size() == acfDirect.size());
    for (const std::pair<const long int, double>& kv : acfFft) {
      CHECK(kv.second == Catch::Approx(acfDirect.at(kv.first)).margin(1e-10));
    }

    // ACF with maxTau filtering
    const std::unordered_map<long int, double> acfFftMaxTau =
      seq.computeDistanceAutocorrelationFromToAtoms(
        { 1, 2 }, { 3, 4 }, -1, false, 25);
    const std::unordered_map<long int, double> acfStreamMaxTau =
      seq.computeDistanceAutocorrelationFromToAtoms(
        { 1, 2 }, { 3, 4 }, static_cast<int>(nFrames), true, 25);
    REQUIRE(acfFftMaxTau.size() == 6); // lags 0, 5, 10, 15, 20, 25
    REQUIRE(acfFftMaxTau.size() == acfStreamMaxTau.size());
    for (const std::pair<const long int, double>& kv : acfFftMaxTau) {
      CHECK(kv.first <= 25);
      CHECK(kv.second ==
            Catch::Approx(acfStreamMaxTau.at(kv.first)).margin(1e-10));
    }

    // Non-uniform fallback (should not use FFT and still agree with streaming)
    writeTrajectoryDump(dumpNonUniform, false);
    pe::UniverseSequence nuSeq;
    nuSeq.initializeFromDumpFile(dataPath.string(), dumpNonUniform.string());
    const std::unordered_map<long int, double> msdNuFast =
      nuSeq.computeMsdForAtoms({ 1, 2 }, 10, false, 30);
    const std::unordered_map<long int, double> msdNuStream =
      nuSeq.computeMsdForAtoms({ 1, 2 }, 10, true, 30);
    REQUIRE(msdNuFast.size() == msdNuStream.size());
    for (const std::pair<const long int, double>& kv : msdNuFast) {
      CHECK(kv.first <= 30);
      CHECK(kv.second == Catch::Approx(msdNuStream.at(kv.first)).margin(1e-10));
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
