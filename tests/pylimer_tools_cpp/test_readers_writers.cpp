#include "../../src/pylimer_tools_cpp/calc/InternalCoordinates.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/io/AveFileReader.h"
#include "../../src/pylimer_tools_cpp/io/CSVSplitter.h"
#include "../../src/pylimer_tools_cpp/io/CompressedStream.h"
#include "../../src/pylimer_tools_cpp/io/DataFileParser.h"
#include "../../src/pylimer_tools_cpp/io/DataFileWriter.h"
#include "../../src/pylimer_tools_cpp/io/DumpFileParser.h"
#include "../../src/pylimer_tools_cpp/io/MappedFileView.h"
#ifdef OPENMP_FOUND
#include "../../src/pylimer_tools_cpp/io/ParallelLineChunks.h"
#endif
#include "catch2/matchers/catch_matchers_container_properties.hpp"
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <locale>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pu = pylimer_tools::utils;
namespace pe = pylimer_tools::entities;

TEST_CASE("FileParsers can be used", "[utils][DumpFileParser][DataFileParser]")
{
  std::cout << "Running test \"FileParsers can be used\"" << std::endl;
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  CHECK(std::filesystem::exists(suspectedPath));

  SECTION("Reading from dump file works")
  {
    std::string inputFile = suspectedPath + "/lammps_dump_small.lammpstrj";
    pu::DumpFileParser parser = pu::DumpFileParser(inputFile);
    CHECK(parser.getFilePath() == inputFile);
    CHECK_THROWS(parser.hasKey("BOX BOUNDS"));
    CHECK(parser.getLength() == 1);
    CHECK_NOTHROW(parser.read());
    CHECK(parser.getLength() == 1);
    CHECK_THROWS(parser.readNGroups(1, 10));
    CHECK_THROWS(parser.readNGroups(10, 1));
    CHECK_THROWS(parser.getValuesForAt<int>(0, "BOX BOUNDS", "notexisting"));
    // call copy constructor
    pu::DumpFileParser parser2 = parser;
    CHECK(parser2.getLength() == 1);

    // test other reading capabilities
    pu::DumpFileParser parser3 =
      pu::DumpFileParser(suspectedPath + "/lammps_dump_small.lammpstrj");
    CHECK(parser3.getValuesForAt<double>(0, "BOX BOUNDS", 1).size() == 3);
    CHECK_THROWS(parser3.getValuesForAt<double>(0, "NOT EXISTING", 9));
    std::vector<int64_t> timeSteps = parser3.readTimeSteps();
    CHECK(timeSteps.size() == 1);
    CHECK(timeSteps[0] == 70764);
    std::vector<std::vector<pe::Atom>> atoms = parser3.readAtoms();
    CHECK(atoms.size() == 1);
    CHECK(atoms[0].size() == 12);
    CHECK(atoms[0][2].getId() == 30000);
    std::vector<pe::Box> boxes = parser3.readBoxes();
    CHECK(boxes.size() == 1);
    CHECK_THAT(boxes[0].getLx(),
               Catch::Matchers::WithinRel(4.8545999999999999e+01));

    // test throws
    CHECK_THROWS(pu::DumpFileParser("not-existing-file.out"));

    // test without atoms
    pu::DumpFileParser parser4 = pu::DumpFileParser(
      suspectedPath + "/lammps_dump_small_no_atoms.lammpstrj");
    CHECK(parser4.getLength() == 1);
    CHECK(parser.getValuesForAt<double>(0, "BOX BOUNDS", 1).size() == 3);
    CHECK(parser.getValuesForAt<double>(0, "BOX BOUNDS", 1)[0] ==
          4.8545999999999999e+01);

    // test CRLF line endings and inline comments on group headers
    const std::string crlfDumpPath =
      suspectedPath + "/tmp_crlf_comments_dump.lammpstrj";
    {
      std::ofstream out(crlfDumpPath, std::ios::binary | std::ios::trunc);
      out << "  # leading comment\r\n"
          << "ITEM: TIMESTEP # first step\r\n"
          << "10\r\n"
          << "ITEM: NUMBER OF ATOMS\r\n"
          << "1\r\n"
          << "ITEM: BOX BOUNDS pp pp pp\r\n"
          << "0.0 5.0\r\n"
          << "0.0 6.0\r\n"
          << "0.0 7.0\r\n"
          << "ITEM: ATOMS id type xs ys zs\r\n"
          << "1 2 0.5 0.5 0.5\r\n"
          << "  ITEM: TIMESTEP # second step\r\n"
          << "20\r\n"
          << "ITEM: NUMBER OF ATOMS\r\n"
          << "1\r\n"
          << "ITEM: BOX BOUNDS pp pp pp\r\n"
          << "0.0 5.0\r\n"
          << "0.0 6.0\r\n"
          << "0.0 7.0\r\n"
          << "ITEM: ATOMS id type xs ys zs\r\n"
          << "1 2 0.2 0.5 0.8\r\n";
    }
    {
      pu::DumpFileParser crlfParser(crlfDumpPath);
      REQUIRE(crlfParser.getLength() == 2);
      const std::vector<int64_t> crlfSteps = crlfParser.readTimeSteps();
      REQUIRE(crlfSteps == std::vector<int64_t>{ 10, 20 });
      CHECK(crlfParser.getValuesForAt<long int>(1, "TIMESTEP", 0) ==
            std::vector<long int>{ 20 });
      const std::vector<std::vector<pe::Atom>> crlfAtoms =
        crlfParser.readAtoms();
      REQUIRE(crlfAtoms.size() == 2);
      CHECK(crlfAtoms[1][0].getX() == Catch::Approx(1.0));
      CHECK(crlfAtoms[1][0].getY() == Catch::Approx(3.0));
      CHECK(crlfAtoms[1][0].getZ() == Catch::Approx(5.6));
      crlfParser.finish();
    }
    std::filesystem::remove(crlfDumpPath);
  }

  SECTION("Reading from data files works")
  {
    pu::DataFileParser parser = pu::DataFileParser();
    parser.read(suspectedPath + "/lammps_data_file.out");
    CHECK(parser.getNrOfAtoms() == 3000);

    // call copy constructor
    pu::DataFileParser parser2 = pu::DataFileParser();
    parser2 = parser;
    CHECK(parser2.getNrOfAtoms() == 3000);
    // test throws
    CHECK_THROWS(parser.read("not-existing-file.out"));

    // test angles reading
    pu::DataFileParser parser3 = pu::DataFileParser();
    parser3.read(suspectedPath + "/lammps_data_file_small_wangles.out");
    CHECK(parser3.getNrOfAngles() == 1);

    // BENCHMARK("DataFileParserOld")
    // {
    //   pu::DataFileParser parser4 = pu::DataFileParser();
    //   parser4.read(suspectedPath + "/big_dump_file_data.out");
    //   return parser4.getNrOfAngles();
    // };

    // BENCHMARK("DataFileParserNew")
    // {
    //   pu::DataFileParser2 parser5 = pu::DataFileParser2();
    //   parser5.read(suspectedPath + "/big_dump_file_data.out");
    //   return parser5.getNrOfAngles();
    // };
  }

  SECTION("Reading large files is sensibly fast")
  {
    pu::DumpFileParser parser =
      pu::DumpFileParser(suspectedPath + "/big_dump_file.lammpstrj");
    // pre-read multiple
    CHECK_NOTHROW(parser.readNGroups(9, 12));
    CHECK(parser.hasKey("BOX BOUNDS") == true);
    CHECK(parser.hasKey("NO EXISTING") == false);

    // pu::DumpFileParser2 parser5 =
    //   pu::DumpFileParser2(suspectedPath + "/big_dump_file.lammpstrj");
    // CHECK(parser5.getLength() == parser.getLength());

    // BENCHMARK("DumpFileParserOld")
    // {
    //   pu::DumpFileParser parser4 =
    //     pu::DumpFileParser(suspectedPath + "/big_dump_file.lammpstrj");
    //   return parser4.getLength();
    // };

    // BENCHMARK("DumpFileParserNew")
    // {
    //   pu::DumpFileParser2 parser5 =
    //     pu::DumpFileParser2(suspectedPath + "/big_dump_file.lammpstrj");
    //   return parser5.getLength();
    // };
  }
};

TEST_CASE("Writers can be used", "[utils][DataFileWriter][DataFileParser]")
{
  std::cout << "Running test \"Writers can be used\"" << std::endl;
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  CHECK(std::filesystem::exists(suspectedPath));

  SECTION("Files are read and written")
  {
    pe::UniverseSequence universeSeq = pe::UniverseSequence();
    std::string largeInputFile =
      suspectedPath + "/structure/network_100_a_46.structure.out";
    universeSeq.initializeFromDataSequence({ { largeInputFile } });
    pe::Universe universe = universeSeq.atIndex(0);

    // add angles
    const pe::AngleList angles = pylimer_tools::calc::detectAngles(universe);
    std::vector<int> angleTypes;
    angleTypes.reserve(angles.size());
    for (size_t i = 0; i < angles.size(); i++) {
      angleTypes.push_back(i % 4);
    }
    universe.addAngles(angles.from, angles.via, angles.to, angleTypes);
    CHECK(universe.getNrOfAngles() > 0);

    // add dihedrals
    const pe::DihedralList detectedAngles =
      pylimer_tools::calc::detectDihedralAngles(universe);
    CHECK(detectedAngles.size() > 0);
    std::vector<int> dihedralAngleTypes;
    dihedralAngleTypes.reserve(detectedAngles.size());
    for (size_t i = 0; i < detectedAngles.size(); i++) {
      dihedralAngleTypes.push_back(1);
    }
    universe.addDihedralAngles(detectedAngles.from,
                               detectedAngles.via1,
                               detectedAngles.via2,
                               detectedAngles.to,
                               dihedralAngleTypes);

    universe.setPropertyValue(1, "charge", 1.05);

    // write data file
    pu::DataFileWriter writer = pu::DataFileWriter(universe);
    writer.configIncludeAngles(true);
    writer.configIncludeDihedralAngles(true);
    writer.configMoleculeIdxForSwap(false);
    writer.configMoveIntoBox(true);
    writer.configAttemptImageReset(true);
    std::string fileToWrite = suspectedPath + "/tmp_data_file.structure.out";
    writer.setCustomAtomFormat(
      "$atomId\t$atomType\t$charge\t$x\t$y\t$z\t$nx\t$ny\t$nz");
    writer.writeToFile(fileToWrite);

    pe::UniverseSequence seq = pe::UniverseSequence();
    seq.setDataFileAtomStyle({ pu::AtomStyle::CHARGE });
    seq.initializeFromDataSequence({ { fileToWrite } });
    pe::Universe readUniverse = seq.atIndex(0);

    CHECK(universe.getNrOfAtoms() == readUniverse.getNrOfAtoms());
    CHECK(universe.getNrOfBonds() == readUniverse.getNrOfBonds());
    CHECK(universe.getNrOfAngles() == readUniverse.getNrOfAngles());
    CHECK(universe.getNrOfDihedralAngles() ==
          readUniverse.getNrOfDihedralAngles());

    const pe::BondList newBonds = readUniverse.getBonds();
    const pe::BondList oldBonds = universe.getBonds();

    REQUIRE(newBonds.size() == oldBonds.size());
    for (size_t i = 0; i < newBonds.size(); i++) {
      CHECK(newBonds.type[i] == oldBonds.type[i]);
      CHECK(std::minmax(newBonds.from[i], newBonds.to[i]) ==
            std::minmax(oldBonds.from[i], oldBonds.to[i]));
    }

    const pe::AngleList& newAngles = readUniverse.getAngles();
    const pe::AngleList& oldAngles = universe.getAngles();

    REQUIRE(newAngles.size() == oldAngles.size());
    for (size_t i = 0; i < newAngles.size(); i++) {
      CHECK(newAngles.type[i] == oldAngles.type[i]);
      CHECK(newAngles.from[i] == oldAngles.from[i]);
      CHECK(newAngles.via[i] == oldAngles.via[i]);
      CHECK(newAngles.to[i] == oldAngles.to[i]);
    }

    std::filesystem::remove(fileToWrite);
  }
}

TEST_CASE("All atom types are supported",
          "[utils][DataFileWriter][DataFileParser][io]")
{
  std::cout << "Running test \"All atom types are supported\"" << std::endl;
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  CHECK(std::filesystem::exists(suspectedPath));

  std::unordered_map<pylimer_tools::utils::AtomStyle, std::vector<std::string>>
    atomPropertiesPerType = {
      { pu::AtomStyle::ANGLE, {} },  // molecule-ID already handled separately
      { pu::AtomStyle::ATOMIC, {} }, // no additional properties
      { pu::AtomStyle::BODY, { "bodyflag", "mass" } },
      { pu::AtomStyle::BOND, {} }, // molecule-ID already handled separately
      { pu::AtomStyle::BPM_SPHERE, { "diameter", "density" } },
      { pu::AtomStyle::CHARGE, { "charge" } },
      { pu::AtomStyle::DIELECTRIC,
        { "charge",
          "mux",
          "muy",
          "muz",
          "area",
          "ed",
          "em",
          "epsilon",
          "curvature" } },
      { pu::AtomStyle::DIPOLE, { "charge", "mux", "muy", "muz" } },
      { pu::AtomStyle::DPD, { "theta" } },
      { pu::AtomStyle::EDPD, { "edpd_temp", "edpd_cv" } },
      { pu::AtomStyle::ELECTRON, { "charge", "espin", "eradius" } },
      { pu::AtomStyle::ELLIPSOID, { "ellipsoidflag", "density" } },
      { pu::AtomStyle::FULL,
        { "charge" } }, // molecule-ID already handled separately
      { pu::AtomStyle::LINE, { "lineflag", "density" } },
      { pu::AtomStyle::MDPD, { "rho" } },
      { pu::AtomStyle::MOLECULAR,
        {} }, // molecule-ID already handled separately
      { pu::AtomStyle::PERI, { "volume", "density" } },
      { pu::AtomStyle::RHEO, { "status", "rho" } },
      { pu::AtomStyle::RHEO_THERMAL, { "status", "rho", "energy" } },
      { pu::AtomStyle::SMD,
        { "volume", "mass", "kradius", "cradius", "x0", "y0", "z0" } },
      { pu::AtomStyle::SPH, { "rho", "esph", "cv" } },
      { pu::AtomStyle::SPHERE, { "diameter", "density" } },
      { pu::AtomStyle::SPIN, { "spx", "spy", "spz", "sp" } },
      // TDPD has variable number of arguments, cannot test like this
      { pu::AtomStyle::TEMPLATE, { "template_index", "template_atom" } },
      { pu::AtomStyle::TRI, { "triangleflag", "density" } },
      { pu::AtomStyle::WAVEPACKET,
        { "charge", "espin", "eradius", "etag", "cs_re", "cs_im" } },
      // HYBRID is complex and typically not tested in isolation
    };

  // Test each atom style
  const std::pair<const pu::AtomStyle, std::vector<std::string>> styleEntry =
    GENERATE_COPY(from_range(atomPropertiesPerType));
  const pu::AtomStyle atomStyle = styleEntry.first;
  const std::vector<std::string>& properties = styleEntry.second;
  const double baseDoubleVal = GENERATE(take(1, random(0.1, 10.0)));
  const int baseIntVal = GENERATE(take(1, random(0, 5)));
  CAPTURE(pu::getAtomStyleString(atomStyle), baseDoubleVal, baseIntVal);

  pe::Universe universe = pe::Universe(10., 10., 10.);

  // Add basic atoms
  universe.addAtoms({ 1, 2, 3, 4, 5 },
                    { 0, 1, 0, 2, 0 },
                    { 1., 2., 3., 4., 5. },
                    { 0., 0., 0., 0., 0. },
                    { 0., 1., 2., 3., 4. },
                    { 0, 0, 0, 1, 1 },
                    { 0, 0, 0, 0, 0 },
                    { 0, 0, 0, 0, 0 });

  // Add bonds for testing
  universe.addBonds({ 1, 2, 3, 4 }, { 2, 3, 4, 5 }, { 1, 1, 1, 1 });

  // Add required properties for this atom style
  size_t propIdx = 0;
  for (const std::string& property : properties) {
    for (int atomId = 1; atomId <= 5; ++atomId) {
      if (property.find("flag") != std::string::npos || property == "status" ||
          property == "template_index" || property == "template_atom" ||
          property == "etag") {
        // Integer properties
        const int intVal =
          (baseIntVal + atomId + static_cast<int>(propIdx)) % 6;
        universe.setPropertyValue(atomId - 1, property.c_str(), intVal);
        CHECK_THAT(universe.getAtom(atomId).getExtraData().at(property),
                   Catch::Matchers::WithinAbs(intVal, 1e-9));
      } else {
        // Double properties
        const double doubleVal = baseDoubleVal +
                                 0.1 * static_cast<double>(atomId) +
                                 0.01 * static_cast<double>(propIdx);
        universe.setPropertyValue(atomId - 1, property.c_str(), doubleVal);
        CHECK_THAT(universe.getAtom(atomId).getExtraData().at(property),
                   Catch::Matchers::WithinRel(doubleVal, 1e-9));
      }
    }
    ++propIdx;
  }

  // Write data file
  pu::DataFileWriter writer = pu::DataFileWriter(universe);
  writer.configAtomStyle(atomStyle);

  std::string atomStyleString = pu::getAtomStyleString(atomStyle);
  std::ranges::replace(atomStyleString, '/', '_');
  const std::string fileToWrite =
    suspectedPath + "/tmp_data_file_" + atomStyleString + ".structure.out";

  writer.writeToFile(fileToWrite);

  // Read it back
  pe::UniverseSequence seq = pe::UniverseSequence();
  seq.setDataFileAtomStyle({ atomStyle });
  seq.initializeFromDataSequence({ { fileToWrite } });

  pe::Universe readUniverse = seq.atIndex(0);

  // Verify properties were preserved
  for (size_t i = 1; i <= 5; ++i) {
    pe::Atom prevAtom = universe.getAtom(i);
    pe::Atom readAtom = readUniverse.getAtom(i);

    CHECK(prevAtom == readAtom);
  }

  // Clean up
  std::filesystem::remove(fileToWrite);
}

TEST_CASE("Data-files can be written with velocities",
          "[utils][DataFileWriter][DataFileParser][io]")
{
  std::cout << "Running test \"Data-files can be written with velocities\""
            << std::endl;
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  CHECK(std::filesystem::exists(suspectedPath));

  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  std::string largeInputFile =
    suspectedPath + "/structure/network_100_a_46.structure.out";
  universeSeq.initializeFromDataSequence({ { largeInputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  universe.removeAllDihedralAngles();
  universe.removeAllAngles();

  // add velocities
  universe.resampleVelocities(1.0, 3.0);

  // write data file
  pu::DataFileWriter writer = pu::DataFileWriter(universe);
  writer.configIncludeVelocities(true);
  writer.configMoleculeIdxForSwap(false);
  writer.configMoveIntoBox(false);
  writer.configIncludeAngles(false);
  writer.configIncludeDihedralAngles(false);
  writer.configAttemptImageReset(false);
  std::string fileToWrite =
    suspectedPath + "/tmp_data_file_with_velocities.structure.out";

  SECTION("Without re-indexing or moving of images")
  {
    writer.configAtomStyle(pu::AtomStyle::MOLECULAR);
    writer.writeToFile(fileToWrite);

    pe::UniverseSequence seq = pe::UniverseSequence();
    seq.initializeFromDataSequence({ { fileToWrite } });

    pe::Universe readUniverse = seq.atIndex(0);

    CHECK(readUniverse.vertexPropertyExists("vx"));
    CHECK(readUniverse.vertexPropertyExists("vy"));
    CHECK(readUniverse.vertexPropertyExists("vz"));

    CHECK(universe.getBox() == readUniverse.getBox());
    CHECK(universe == readUniverse);
  }

  SECTION("Coordinates into box")
  {
    writer.configAtomStyle(pu::AtomStyle::ANGLE);
    writer.configMoveIntoBox(true);
    writer.writeToFile(fileToWrite);

    pe::UniverseSequence seq = pe::UniverseSequence();
    seq.initializeFromDataSequence({ { fileToWrite } });

    pe::Universe readUniverse = seq.atIndex(0);

    CHECK(readUniverse.vertexPropertyExists("vx"));
    CHECK(readUniverse.vertexPropertyExists("vy"));
    CHECK(readUniverse.vertexPropertyExists("vz"));

    REQUIRE(universe.getBox() == readUniverse.getBox());
    std::vector<pe::Atom> atoms = universe.getAtoms();
    for (size_t i = 0; i < atoms.size(); i++) {
      pe::Atom readAtom = readUniverse.getAtom(atoms[i].getId());
      REQUIRE(atoms[i].getId() == readAtom.getId());
      Eigen::Vector3d prevCoords =
        atoms[i].getUnwrappedCoordinates(universe.getBox());
      Eigen::Vector3d readCoords =
        readAtom.getUnwrappedCoordinates(readUniverse.getBox());

      CHECK(prevCoords.isApprox(readCoords));
    }
  }

  std::filesystem::remove(fileToWrite);
}

TEST_CASE("Atom type FULL can be read/written",
          "[DataFileWriter][DataFileParser][io]")
{
  std::cout << "Running test \"Atom type FULL can be read/written\"";

  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  CHECK(std::filesystem::exists(suspectedPath));

  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  std::string largeInputFile =
    suspectedPath + "/structure/network_100_a_46.structure.out";
  universeSeq.initializeFromDataSequence({ { largeInputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  universe.removeAllDihedralAngles();
  universe.removeAllAngles();

  // add velocities
  universe.resampleVelocities(1.0, 3.0);
  // add charge
  universe.setPropertyValue(0, "charge", 1.075);

  // write data file
  pu::DataFileWriter writer = pu::DataFileWriter(universe);
  writer.configAtomStyle(pu::AtomStyle::FULL);
  std::string fileToWrite =
    suspectedPath + "/tmp_data_file_style_full.structure.out";
  writer.writeToFile(fileToWrite);

  // read it again
  pu::DataFileParser parser = pu::DataFileParser();
  parser.read(fileToWrite, pu::AtomStyle::FULL);
  CHECK(parser.getAdditionalAtomData().at("charge").size() ==
        universe.getNrOfAtoms());
  CHECK_THAT(parser.getAdditionalAtomData().at("charge")[0],
             Catch::Matchers::WithinRel(1.075));

  std::filesystem::remove(fileToWrite);
}

TEST_CASE("DataFileWriter handles edge cases, reuse, HYBRID, and TDPD",
          "[utils][DataFileWriter][DataFileParser][io]")
{
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  CHECK(std::filesystem::exists(suspectedPath));

  SECTION("Reindexing atoms also reindexes Velocities and uses 1-based IDs")
  {
    pe::Universe u(10., 10., 10.);
    u.addAtoms({ 10, 20, 30 },
               { 1, 1, 1 },
               { 1.0, 2.0, 3.0 },
               { 0.5, 1.5, 2.5 },
               { 0.0, 0.0, 0.0 },
               { 0, 0, 0 },
               { 0, 0, 0 },
               { 0, 0, 0 });
    u.addBonds({ 10, 20 }, { 20, 30 }, { 1, 1 });
    u.addAngles({ 10 }, { 20 }, { 30 }, { 1 });
    u.setPropertyValue(0, "vx", 1.25);
    u.setPropertyValue(0, "vy", -2.5);
    u.setPropertyValue(0, "vz", 3.75);
    u.setPropertyValue(1, "vx", 4.0);
    u.setPropertyValue(1, "vy", 5.0);
    u.setPropertyValue(1, "vz", 6.0);
    u.setPropertyValue(2, "vx", -7.0);
    u.setPropertyValue(2, "vy", 8.0);
    u.setPropertyValue(2, "vz", -9.0);

    std::string outPath =
      suspectedPath + "/tmp_data_file_reindex_velocities.structure.out";
    pu::DataFileWriter writer(u);
    writer.configReindexAtoms(true);
    writer.configIncludeDihedralAngles(false);
    writer.writeToFile(outPath);

    pu::DataFileParser parser;
    parser.read(outPath, pu::AtomStyle::ANGLE);
    REQUIRE(parser.getNrOfAtoms() == 3);
    CHECK(parser.getBondIds() == std::vector<int64_t>{ 1, 2 });
    CHECK(parser.getAngleIds() == std::vector<int64_t>{ 1 });

    pe::UniverseSequence seq;
    seq.initializeFromDataSequence({ { outPath } });
    pe::Universe readU = seq.atIndex(0);
    CHECK(readU.getNrOfAtoms() == 3);
    CHECK(readU.getAtom(1).getId() == 1);
    CHECK(readU.getAtom(2).getId() == 2);
    CHECK(readU.getAtom(3).getId() == 3);
    CHECK_THAT(readU.getPropertyValues<double>("vx")[0],
               Catch::Matchers::WithinRel(1.25, 1e-12));
    CHECK_THAT(readU.getPropertyValues<double>("vy")[1],
               Catch::Matchers::WithinRel(5.0, 1e-12));
    CHECK_THAT(readU.getPropertyValues<double>("vz")[2],
               Catch::Matchers::WithinRel(-9.0, 1e-12));

    // Reuse same writer for another universe with reindexAtoms=false
    pe::Universe u2(5., 5., 5.);
    u2.addAtoms({ 100, 200 },
                { 1, 1 },
                { 1.0, 2.0 },
                { 1.0, 2.0 },
                { 1.0, 2.0 },
                { 0, 0 },
                { 0, 0 },
                { 0, 0 });
    writer.setUniverseToWrite(u2);
    writer.configReindexAtoms(false);
    writer.writeToFile(outPath);

    pu::DataFileParser parser2;
    parser2.read(outPath, pu::AtomStyle::ANGLE);
    CHECK(parser2.getNrOfAtoms() == 2);
    CHECK(parser2.getNrOfBonds() == 0);
    CHECK(parser2.getNrOfBondTypes() == 0);
    CHECK(parser2.getAtomIds() == std::vector<int64_t>{ 100, 200 });

    std::filesystem::remove(outPath);
  }

  SECTION("Junctions with degree > 2 and type != crossLinkerType are written")
  {
    pe::Universe u(10., 10., 10.);
    // Atom 1 has degree 3, type 1, while crossLinkerType is default (2)
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 0.0, 1.0, 0.0, 0.0 },
               { 0.0, 0.0, 1.0, 0.0 },
               { 0.0, 0.0, 0.0, 1.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 1, 1 }, { 2, 3, 4 }, { 1, 1, 1 });

    std::string outPath =
      suspectedPath + "/tmp_data_file_deg3_junction.structure.out";
    pu::DataFileWriter writer(u);
    writer.configCrosslinkerType(2);
    writer.writeToFile(outPath);

    pe::UniverseSequence seq;
    seq.initializeFromDataSequence({ { outPath } });
    pe::Universe readU = seq.atIndex(0);
    CHECK(readU.getNrOfAtoms() == 4);
    CHECK(readU.getNrOfBonds() == 3);

    std::filesystem::remove(outPath);
  }

  SECTION("HYBRID and TDPD atom styles round-trip")
  {
    pe::Universe u(10., 10., 10.);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { 1.0, 2.0 },
               { 3.0, 4.0 },
               { 5.0, 6.0 },
               { 0, 0 },
               { 0, 0 },
               { 0, 0 });
    u.addBonds({ 1 }, { 2 }, std::vector<int>{ 1 });
    u.setPropertyValue(0, "charge", -0.5);
    u.setPropertyValue(1, "charge", 0.5);

    std::string outPath =
      suspectedPath + "/tmp_data_file_hybrid_tdpd.structure.out";
    pu::DataFileWriter writer(u);
    writer.configAtomStyles(
      { pu::AtomStyle::HYBRID, pu::AtomStyle::BOND, pu::AtomStyle::CHARGE });
    writer.writeToFile(outPath);

    pe::UniverseSequence seq;
    seq.initializeFromDataSequence({ { outPath } });
    pe::Universe readHybrid = seq.atIndex(0);
    CHECK(readHybrid.getNrOfAtoms() == 2);
    CHECK_THAT(readHybrid.getAtom(1).getExtraData().at("charge"),
               Catch::Matchers::WithinRel(-0.5, 1e-12));
    CHECK_THAT(readHybrid.getAtom(2).getExtraData().at("charge"),
               Catch::Matchers::WithinRel(0.5, 1e-12));

    // Now test TDPD with 3 species
    u.setPropertyValue(0, "cc1", 0.1);
    u.setPropertyValue(0, "cc2", 0.2);
    u.setPropertyValue(0, "cc3", 0.3);
    u.setPropertyValue(1, "cc1", 0.4);
    u.setPropertyValue(1, "cc2", 0.5);
    u.setPropertyValue(1, "cc3", 0.6);

    writer.setUniverseToWrite(u);
    writer.configAtomStyle(pu::AtomStyle::TDPD);
    writer.configTdpdSpeciesCount(0); // auto-detect 3 species
    writer.writeToFile(outPath);

    pe::UniverseSequence seqTdpd;
    seqTdpd.initializeFromDataSequence({ { outPath } });
    pe::Universe readTdpd = seqTdpd.atIndex(0);
    CHECK(readTdpd.getNrOfAtoms() == 2);
    CHECK_THAT(readTdpd.getAtom(1).getExtraData().at("cc3"),
               Catch::Matchers::WithinRel(0.3, 1e-12));
    CHECK_THAT(readTdpd.getAtom(2).getExtraData().at("cc3"),
               Catch::Matchers::WithinRel(0.6, 1e-12));

    std::filesystem::remove(outPath);
  }

  SECTION("Custom atom format handles $x0, underscores, and full precision")
  {
    pe::Universe u(10., 10., 10.);
    const double preciseX = 1.23456789012345;
    u.addAtoms(
      { 1 }, { 1 }, { preciseX }, { 2.0 }, { 3.0 }, { 0 }, { 0 }, { 0 });
    u.setPropertyValue(0, "x0", 9.87654321098765);
    u.setPropertyValue(0, "template_index", 4.0);

    std::string outPath =
      suspectedPath + "/tmp_data_file_custom_fmt.structure.out";
    pu::DataFileWriter writer(u);
    writer.setCustomAtomFormat(
      "\t$atomId\t$atomType\t$x0\t$template_index\t$x\t$y\t$z\t$nx\t$ny\t$nz");
    writer.writeToFile(outPath);

    std::ifstream in(outPath);
    std::string content((std::istreambuf_iterator<char>(in)),
                        std::istreambuf_iterator<char>());
    CHECK(content.find("9.87654321098765") != std::string::npos);
    CHECK(content.find("1.23456789012345") != std::string::npos);

    std::filesystem::remove(outPath);
  }
}

TEST_CASE("AveFileReader works", "[AveFileReader][io][utils]")
{
  std::cout << "Running test \"AveFileReader works\"" << std::endl;
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  CHECK(std::filesystem::exists(suspectedPath));
  pu::AveFileReader reader =
    pu::AveFileReader(suspectedPath + "/example_avg_file.out.avg.txt");

  CHECK(reader.getNrOfRows() == 5);
  CHECK(reader.getNrOfColumns() == 3);
  std::vector<std::string> columnNames = reader.getColumnNames();
  CHECK(columnNames.size() == 3);
  CHECK(columnNames[0] == "TimeStep");
  CHECK(columnNames[2] == "else");
  std::vector<std::vector<double>> data = reader.getData();
  CHECK(data[0][0] == 100);
  CHECK(data[2][1] == 6000);
  CHECK(data[0].size() == 5);

  SECTION("Autocorrelation is correct")
  {
    std::vector<size_t> dts = { 1, 2 };
    std::vector<double> results = reader.autocorrelateColumn(2, dts);
    CHECK(results.size() == dts.size());
    // ((5000*6000)+(6000*1000)+(1000*8000)+(8000*9000))/4
    CHECK(results[0] == Catch::Approx(29000000.0));
  }

  SECTION("Autocorrelation works on columns")
  {
    std::vector<double> results =
      reader.autocorrelateColumnDifference(1, 2, { 1, 2 });
    CHECK(results.size() == 2);
  }

  SECTION("Fresh AveFileReader autocorrelates without prior getData and "
          "handles errors")
  {
    pu::AveFileReader freshReader =
      pu::AveFileReader(suspectedPath + "/example_avg_file.out.avg.txt");
    std::vector<double> r1 = freshReader.autocorrelateColumn(2, { 1 });
    CHECK(r1.size() == 1);

    pu::AveFileReader freshReader2 =
      pu::AveFileReader(suspectedPath + "/example_avg_file.out.avg.txt");
    std::vector<double> r2 =
      freshReader2.autocorrelateColumnDifference(1, 2, { 1 });
    CHECK(r2.size() == 1);

    pu::AveFileReader missingReader("/nonexistent/path/to/avg_file.txt");
    CHECK_THROWS(missingReader.getData());
  }

  SECTION("AveFileReader handles CRLF, blank lines, multi-space/tab headers, "
          "and zero-row files")
  {
    const std::filesystem::path crlfAvePath =
      std::filesystem::temp_directory_path() / "pylimer_test_ave_crlf.txt";
    {
      std::ofstream out(crlfAvePath, std::ios::binary | std::ios::trunc);
      out << "\r\n"
          << "# Time-averaged data\r\n"
          << "#   TimeStep\t  c_temp    v_press  \r\n"
          << "\r\n"
          << "100   1.5   2.5 # inline comment\r\n"
          << "\r\n"
          << "200\t2.0\t3.5\r\n"
          << "   \r\n";
    }
    {
      pu::AveFileReader crlfReader(crlfAvePath.string());
      CHECK(crlfReader.getColumnNames() ==
            std::vector<std::string>{ "TimeStep", "c_temp", "v_press" });
      CHECK(crlfReader.getNrOfColumns() == 3);
      CHECK(crlfReader.getNrOfRows() == 2);
      const std::vector<std::vector<double>>& d = crlfReader.getData();
      REQUIRE(d.size() == 3);
      CHECK(d[0] == std::vector<double>{ 100.0, 200.0 });
      CHECK(d[1] == std::vector<double>{ 1.5, 2.0 });
      CHECK(d[2] == std::vector<double>{ 2.5, 3.5 });
    }
    std::filesystem::remove(crlfAvePath);

    const std::filesystem::path zeroRowAvePath =
      std::filesystem::temp_directory_path() /
      "pylimer_test_ave_empty_rows.txt";
    {
      std::ofstream out(zeroRowAvePath, std::ios::binary | std::ios::trunc);
      out << "# Header\r\n# Step Val\r\n\r\n";
    }
    {
      pu::AveFileReader zeroReader(zeroRowAvePath.string());
      CHECK(zeroReader.getNrOfRows() == 0);
      CHECK(zeroReader.getData()[0].empty());
    }
    std::filesystem::remove(zeroRowAvePath);
  }

  SECTION("AveFileReader FFT autocorrelation path matches direct calculation")
  {
    constexpr size_t nRows = 2048;
    constexpr size_t nLags = 512;
    const std::filesystem::path fftAvePath =
      std::filesystem::temp_directory_path() / "pylimer_test_ave_fft.txt";

    std::vector<double> col1(nRows);
    std::vector<double> col2(nRows);
    std::vector<double> diff(nRows);
    {
      std::ofstream out(fftAvePath, std::ios::binary | std::ios::trunc);
      out << std::setprecision(17);
      out << "# Step c1 c2\n";
      for (size_t i = 0; i < nRows; ++i) {
        const double x = static_cast<double>(i);
        col1[i] = std::sin(0.07 * x) + 0.3 * std::cos(0.21 * x) - 0.1;
        col2[i] = 0.5 * std::cos(0.05 * x) - 0.2 * std::sin(0.13 * x) + 0.4;
        diff[i] = col1[i] - col2[i];
        out << i << " " << col1[i] << " " << col2[i] << "\n";
      }
    }

    std::vector<size_t> dts;
    dts.reserve(nLags);
    for (size_t dt = 0; dt < nLags; ++dt) {
      dts.push_back(dt);
    }

    pu::AveFileReader fftReader(fftAvePath.string());
    const std::vector<double> ac1 = fftReader.autocorrelateColumn(1, dts);
    const std::vector<double> acDiff =
      fftReader.autocorrelateColumnDifference(1, 2, dts);
    REQUIRE(ac1.size() == nLags);
    REQUIRE(acDiff.size() == nLags);

    for (size_t i = 0; i < nLags; ++i) {
      const size_t dt = dts[i];
      double sum1 = 0.0;
      double sumDiff = 0.0;
      for (size_t t = 0; t + dt < nRows; ++t) {
        sum1 += col1[t] * col1[t + dt];
        sumDiff += diff[t] * diff[t + dt];
      }
      const double denom = static_cast<double>(nRows - dt);
      CHECK_THAT(ac1[i], Catch::Matchers::WithinAbs(sum1 / denom, 1e-10));
      CHECK_THAT(acDiff[i], Catch::Matchers::WithinAbs(sumDiff / denom, 1e-10));
    }

    std::filesystem::remove(fftAvePath);
  }
}

TEST_CASE("CSVSplitter splits without leaking temp files",
          "[CSVSplitter][io][utils]")
{
  const std::filesystem::path tempDir = std::filesystem::temp_directory_path();
  auto countTempCsvFiles = [&tempDir]() -> size_t {
    size_t count = 0;
    for (const std::filesystem::directory_entry& entry :
         std::filesystem::directory_iterator(tempDir)) {
      const std::string name = entry.path().filename().string();
      if (name.starts_with("pylimer_csv_") && name.ends_with(".tmp")) {
        ++count;
      }
    }
    return count;
  };

  const size_t initialTempCount = countTempCsvFiles();

  // Empty file should not create any temporary files
  const std::filesystem::path emptyInput =
    tempDir / "pylimer_test_csv_empty.txt";
  {
    std::ofstream out(emptyInput);
  }
  const std::vector<std::string> emptyResults =
    pu::splitCSV(emptyInput.string(), " ");
  CHECK(emptyResults.empty());
  CHECK(countTempCsvFiles() == initialTempCount);
  std::filesystem::remove(emptyInput);

  // Multi-section file should create only the returned temporary files
  const std::filesystem::path multiInput =
    tempDir / "pylimer_test_csv_multi.txt";
  {
    std::ofstream out(multiInput);
    out << "Step a b\n";
    out << "1 2 3\n";
    out << "Step a b c\n";
    out << "1 2 3 4\n";
  }
  const std::vector<std::string> results =
    pu::splitCSV(multiInput.string(), " ");
  CHECK(results.size() == 2);
  CHECK(countTempCsvFiles() == initialTempCount + results.size());

  for (const std::string& tmpPath : results) {
    CHECK(std::filesystem::exists(tmpPath));
    std::filesystem::remove(tmpPath);
  }
  std::filesystem::remove(multiInput);
}

namespace {
struct TempFileGuard
{
  std::filesystem::path path;
  explicit TempFileGuard(const std::string& filename)
    : path(std::filesystem::temp_directory_path() / filename)
  {
  }
  ~TempFileGuard()
  {
    std::error_code ec;
    std::filesystem::remove(path, ec);
  }
  void writeBinary(const std::string& content) const
  {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    REQUIRE(out.is_open());
    out.write(content.data(), static_cast<std::streamsize>(content.size()));
    REQUIRE(out.good());
  }
};
} // namespace

TEST_CASE("DumpFileParser handles boundary cases",
          "[utils][DumpFileParser][io]")
{
  SECTION("No trailing newline at EOF and zero-atom timestep")
  {
    TempFileGuard tmp("pylimer_test_dump_no_eof_nl.lammpstrj");
    tmp.writeBinary("ITEM: TIMESTEP\r\n"
                    "0\r\n"
                    "ITEM: NUMBER OF ATOMS\r\n"
                    "0\r\n"
                    "ITEM: BOX BOUNDS pp pp pp\r\n"
                    "-1.5 2.5\r\n"
                    "0.0 4.0\r\n"
                    "1.0e-1 3.1e+0\r\n"
                    "ITEM: ATOMS id type x y z\r\n"
                    "ITEM: TIMESTEP\r\n"
                    "5\r\n"
                    "ITEM: NUMBER OF ATOMS\r\n"
                    "1\r\n"
                    "ITEM: BOX BOUNDS pp pp pp\r\n"
                    "0.0 10.0\r\n"
                    "0.0 10.0\r\n"
                    "0.0 10.0\r\n"
                    "ITEM: ATOMS id type x y z\r\n"
                    "7 3 1.25 2.5 3.75");

    pu::DumpFileParser parser(tmp.path.string());
    REQUIRE(parser.getLength() == 2);
    CHECK(parser.readTimeSteps() == std::vector<int64_t>{ 0, 5 });

    const std::vector<pe::Box> boxes = parser.readBoxes();
    REQUIRE(boxes.size() == 2);
    CHECK(boxes[0].getLx() == Catch::Approx(4.0));
    CHECK(boxes[0].getLy() == Catch::Approx(4.0));
    CHECK(boxes[0].getLz() == Catch::Approx(3.0));

    const std::vector<std::vector<pe::Atom>> atoms = parser.readAtoms();
    REQUIRE(atoms.size() == 2);
    CHECK(atoms[0].empty());
    REQUIRE(atoms[1].size() == 1);
    CHECK(atoms[1][0].getId() == 7);
    CHECK(atoms[1][0].getType() == 3);
    CHECK(atoms[1][0].getX() == Catch::Approx(1.25));
    CHECK(atoms[1][0].getY() == Catch::Approx(2.5));
    CHECK(atoms[1][0].getZ() == Catch::Approx(3.75));
  }

  SECTION("CRLF and LF produce identical results across coordinate formats")
  {
    const std::string lfContent = "ITEM: TIMESTEP\n"
                                  "100\n"
                                  "ITEM: NUMBER OF ATOMS\n"
                                  "2\n"
                                  "ITEM: BOX BOUNDS pp pp pp\n"
                                  "0.0 10.0\n"
                                  "0.0 20.0\n"
                                  "0.0 30.0\n"
                                  "ITEM: ATOMS type z y x id\n"
                                  "2 3.0 2.0 1.0 10\n"
                                  "1 6.0 4.0 2.0 20\n"
                                  "ITEM: TIMESTEP\n"
                                  "200\n"
                                  "ITEM: NUMBER OF ATOMS\n"
                                  "1\n"
                                  "ITEM: BOX BOUNDS pp pp pp\n"
                                  "0.0 10.0\n"
                                  "0.0 20.0\n"
                                  "0.0 30.0\n"
                                  "ITEM: ATOMS id type xsu ysu zsu vx\n"
                                  "10 2 0.5 0.25 0.1 1.5\n";

    std::string crlfContent;
    crlfContent.reserve(lfContent.size() + 32);
    for (const char c : lfContent) {
      if (c == '\n') {
        crlfContent.push_back('\r');
      }
      crlfContent.push_back(c);
    }

    TempFileGuard lfTmp("pylimer_test_dump_lf.lammpstrj");
    TempFileGuard crlfTmp("pylimer_test_dump_crlf.lammpstrj");
    lfTmp.writeBinary(lfContent);
    crlfTmp.writeBinary(crlfContent);

    pu::DumpFileParser lfParser(lfTmp.path.string());
    pu::DumpFileParser crlfParser(crlfTmp.path.string());

    REQUIRE(lfParser.getLength() == 2);
    REQUIRE(crlfParser.getLength() == 2);

    const pu::ReadDumpFileSections lfSections = lfParser.readDumpFileSections(
      pu::ReadableDumpFileSections::TIMESTEP |
      pu::ReadableDumpFileSections::BOX | pu::ReadableDumpFileSections::ATOM |
      pu::ReadableDumpFileSections::EXTRA_ATOM);
    const pu::ReadDumpFileSections crlfSections =
      crlfParser.readDumpFileSections(pu::ReadableDumpFileSections::TIMESTEP |
                                      pu::ReadableDumpFileSections::BOX |
                                      pu::ReadableDumpFileSections::ATOM |
                                      pu::ReadableDumpFileSections::EXTRA_ATOM);

    CHECK(lfSections.timesteps == crlfSections.timesteps);
    REQUIRE(lfSections.atoms.size() == 2);
    REQUIRE(crlfSections.atoms.size() == 2);
    CHECK(lfSections.atoms[0][0] == crlfSections.atoms[0][0]);
    CHECK(lfSections.atoms[0][1] == crlfSections.atoms[0][1]);
    CHECK(lfSections.atoms[1][0] == crlfSections.atoms[1][0]);
    CHECK(crlfSections.atoms[1][0].getX() == Catch::Approx(5.0));
    CHECK(crlfSections.atoms[1][0].getY() == Catch::Approx(5.0));
    CHECK(crlfSections.atoms[1][0].getZ() == Catch::Approx(3.0));
    CHECK(lfSections.extraAtomsData[1].at("vx") ==
          crlfSections.extraAtomsData[1].at("vx"));
    CHECK(crlfSections.extraAtomsData[1].at("vx") ==
          std::vector<double>{ 1.5 });
  }

  SECTION("Chunk boundary (>256 KiB) with CRLF and random group access")
  {
    TempFileGuard tmp("pylimer_test_dump_large_crlf.lammpstrj");
    std::string content;
    content.reserve(300 * 1024);
    // Step 0: enough atoms to exceed 256 KiB scan buffer
    const int nAtoms = 12000;
    content += "ITEM: TIMESTEP\r\n0\r\n";
    content += "ITEM: NUMBER OF ATOMS\r\n" + std::to_string(nAtoms) + "\r\n";
    content +=
      "ITEM: BOX BOUNDS pp pp pp\r\n0.0 10.0\r\n0.0 10.0\r\n0.0 10.0\r\n";
    content += "ITEM: ATOMS id type x y z ix iy iz\r\n";
    for (int i = 1; i <= nAtoms; ++i) {
      content += std::to_string(i) + " 1 1.0 2.0 3.0 0 0 0\r\n";
    }
    // Step 1 after 256 KiB boundary
    content += "ITEM: TIMESTEP\r\n42\r\n";
    content += "ITEM: NUMBER OF ATOMS\r\n1\r\n";
    content +=
      "ITEM: BOX BOUNDS pp pp pp\r\n0.0 10.0\r\n0.0 10.0\r\n0.0 10.0\r\n";
    content += "ITEM: ATOMS id type x y z ix iy iz\r\n";
    content += "9999 2 4.0 5.0 6.0 1 -1 2\r\n";
    REQUIRE(content.size() > 260 * 1024);
    tmp.writeBinary(content);

    pu::DumpFileParser parser(tmp.path.string());
    REQUIRE(parser.getLength() == 2);
    CHECK(parser.readTimeSteps() == std::vector<int64_t>{ 0, 42 });

    // Random access in reverse order + forgetAt
    parser.readGroupByIdx(1);
    CHECK(parser.getValuesForAt<long int>(1, "ATOMS", "id") ==
          std::vector<long int>{ 9999 });
    CHECK(parser.getValuesForAt<int>(1, "ATOMS", "ix") ==
          std::vector<int>{ 1 });
    parser.forgetAt(1);
    CHECK(parser.getValuesForAt<long int>(0, "TIMESTEP", 0) ==
          std::vector<long int>{ 0 });
    CHECK(parser.getValuesForAt<long int>(1, "TIMESTEP", 0) ==
          std::vector<long int>{ 42 });
  }

  SECTION("Truncated and closed-file error handling")
  {
    pu::DumpFileParser pClosed;
    CHECK_THROWS_AS(pClosed.readGroupByIdx(0), std::runtime_error);

    TempFileGuard emptyDump("pylimer_test_dump_empty.lammpstrj");
    emptyDump.writeBinary("   # comment only\r\n\r\n");
    pu::DumpFileParser pEmpty(emptyDump.path.string());
    CHECK(pEmpty.getLength() == 0);
    CHECK(pEmpty.readTimeSteps().empty());
    CHECK_NOTHROW(pEmpty.read());

    SECTION("Truncated or malformed dump files throw std::runtime_error")
    {
      std::string filename;
      std::string content;
      int readMode = 0; // 0 = readTimeSteps, 1 = readBoxes, 2 = readAtoms
      std::tie(filename, content, readMode) =
        GENERATE(table<std::string, std::string, int>({
          { "pylimer_test_dump_trunc_ts.lammpstrj", "ITEM: TIMESTEP\r\n", 0 },
          { "pylimer_test_dump_trunc_box.lammpstrj",
            "ITEM: TIMESTEP\n0\nITEM: BOX BOUNDS pp pp pp\n0 1\n",
            1 },
          { "pylimer_test_dump_trunc_atoms.lammpstrj",
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 1\n0 1\n0 1\n"
            "ITEM: ATOMS id type x y z\n1 1 0.1 0.2 0.3\n",
            2 },
          { "pylimer_test_dump_bad_atom.lammpstrj",
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
            "ITEM: ATOMS id type x y z ix iy iz\n1 1 0.5 0.5\n",
            2 },
        }));
      CAPTURE(filename, readMode);

      TempFileGuard tmp(filename);
      tmp.writeBinary(content);
      pu::DumpFileParser parser(tmp.path.string());
      if (readMode == 0) {
        CHECK_THROWS_AS(parser.readTimeSteps(), std::runtime_error);
      } else if (readMode == 1) {
        CHECK_THROWS_AS(parser.readBoxes(), std::runtime_error);
      } else {
        CHECK_THROWS_AS(parser.readAtoms(), std::runtime_error);
      }
    }
  }

  SECTION("Scaled coordinates respect non-zero lower box bounds and 64-bit IDs")
  {
    TempFileGuard tmp("pylimer_test_dump_shifted_box.lammpstrj");
    tmp.writeBinary("ITEM: TIMESTEP\n10\n"
                    "ITEM: NUMBER OF ATOMS\n1\n"
                    "ITEM: BOX BOUNDS pp pp pp\n"
                    "-5.0 5.0\n"
                    "2.0 12.0\n"
                    "-10.0 0.0\n"
                    "ITEM: ATOMS id type xs ys zs\n"
                    "5000000000 2 0.5 0.25 0.8\n");

    pu::DumpFileParser parser(tmp.path.string());
    const std::vector<std::vector<pe::Atom>> atoms = parser.readAtoms();
    REQUIRE(atoms.size() == 1);
    REQUIRE(atoms[0].size() == 1);
    CHECK(atoms[0][0].getId() == 5000000000L);
    CHECK(atoms[0][0].getType() == 2);
    CHECK(atoms[0][0].getX() == Catch::Approx(0.0));
    CHECK(atoms[0][0].getY() == Catch::Approx(4.5));
    CHECK(atoms[0][0].getZ() == Catch::Approx(-2.0));
  }

  SECTION("Uppercase custom atom columns, box bounds abc, and invalid columns")
  {
    TempFileGuard tmp("pylimer_test_dump_upper_cols.lammpstrj");
    tmp.writeBinary("ITEM: TIMESTEP\n5\n"
                    "ITEM: NUMBER OF ATOMS\n2\n"
                    "ITEM: BOX BOUNDS abc\n"
                    "-1.0 9.0\n"
                    "0.0 10.0\n"
                    "2.0 12.0\n"
                    "ITEM: ATOMS id type x y z KE PE\n"
                    "10 1 1.0 2.0 3.0 0.25 -1.5\n"
                    "20 2 4.0 5.0 6.0 0.75 -2.5\n");

    pu::DumpFileParser parser(tmp.path.string());
    parser.read();

    CHECK(parser.hasKey("TIMESTEP"));
    CHECK(parser.hasKey("NUMBER OF ATOMS"));
    CHECK(parser.hasKey("BOX BOUNDS"));
    CHECK(parser.hasKey("ATOMS"));
    CHECK(parser.keyHasColumn("ATOMS", "KE"));
    CHECK(parser.keyHasColumn("ATOMS", "PE"));
    CHECK_FALSE(parser.keyHasColumn("ATOMS", "NONEXISTENT"));

    CHECK(parser.getValuesForAt<double>(0, "ATOMS", "KE") ==
          std::vector<double>{ 0.25, 0.75 });
    CHECK(parser.getValuesForAt<double>(0, "ATOMS", "PE") ==
          std::vector<double>{ -1.5, -2.5 });
    CHECK(parser.getValuesForAt<double>(0, "BOX BOUNDS", 0) ==
          std::vector<double>{ -1.0, 0.0, 2.0 });
    CHECK(parser.getValuesForAt<double>(0, "BOX BOUNDS", 1) ==
          std::vector<double>{ 9.0, 10.0, 12.0 });

    CHECK_THROWS_AS(parser.getValuesForAt<long int>(0, "TIMESTEP", "missing"),
                    std::invalid_argument);
    CHECK_THROWS_AS(parser.getValuesForAt<int>(0, "NUMBER OF ATOMS", "missing"),
                    std::invalid_argument);

    TempFileGuard singleColTmp("pylimer_test_dump_single_col.lammpstrj");
    singleColTmp.writeBinary("ITEM: TIMESTEP\n0\n"
                             "ITEM: NUMBER OF ATOMS\n1\n"
                             "ITEM: BOX BOUNDS pp pp pp\n"
                             "0.0 1.0\n0.0 1.0\n0.0 1.0\n"
                             "ITEM: ATOMS id\n"
                             "42\n");
    pu::DumpFileParser singleColParser(singleColTmp.path.string());
    singleColParser.read();
    CHECK(singleColParser.getValuesForAt<long int>(0, "ATOMS", "id") ==
          std::vector<long int>{ 42 });
    CHECK_THROWS_AS(
      singleColParser.getValuesForAt<long int>(0, "ATOMS", "missing"),
      std::invalid_argument);
  }

  SECTION("Frame-varying ITEM: ATOMS schemas across frames")
  {
    TempFileGuard tmp("pylimer_test_dump_varying_schema.lammpstrj");
    tmp.writeBinary("ITEM: TIMESTEP\n0\n"
                    "ITEM: NUMBER OF ATOMS\n2\n"
                    "ITEM: BOX BOUNDS pp pp pp\n"
                    "0.0 10.0\n0.0 10.0\n0.0 10.0\n"
                    "ITEM: ATOMS id type x y z\n"
                    "1 1 1.0 2.0 3.0\n"
                    "2 2 4.0 5.0 6.0\n"
                    "ITEM: TIMESTEP\n10\n"
                    "ITEM: NUMBER OF ATOMS\n2\n"
                    "ITEM: BOX BOUNDS pp pp pp\n"
                    "0.0 10.0\n0.0 10.0\n0.0 10.0\n"
                    "ITEM: ATOMS id z y x KE\n"
                    "1 3.5 2.5 1.5 9.0\n"
                    "2 6.5 5.5 4.5 8.0\n");

    pu::DumpFileParser parser(tmp.path.string());
    parser.read();

    CHECK(parser.getValuesForAt<int>(0, "ATOMS", "type") ==
          std::vector<int>{ 1, 2 });
    CHECK(parser.getValuesForAt<double>(0, "ATOMS", "x") ==
          std::vector<double>{ 1.0, 4.0 });
    CHECK(parser.getValuesForAt<double>(1, "ATOMS", "x") ==
          std::vector<double>{ 1.5, 4.5 });
    CHECK(parser.getValuesForAt<double>(1, "ATOMS", "z") ==
          std::vector<double>{ 3.5, 6.5 });
    CHECK(parser.getValuesForAt<double>(1, "ATOMS", "KE") ==
          std::vector<double>{ 9.0, 8.0 });
    CHECK_THROWS_AS(parser.getValuesForAt<int>(1, "ATOMS", "type"),
                    std::invalid_argument);
    CHECK_THROWS_AS(parser.getValuesForAt<double>(0, "ATOMS", "KE"),
                    std::invalid_argument);
  }

  SECTION("EXTRA_ATOM alone without ATOM flag")
  {
    TempFileGuard tmp("pylimer_test_dump_extra_only.lammpstrj");
    tmp.writeBinary("ITEM: TIMESTEP\n1\n"
                    "ITEM: NUMBER OF ATOMS\n2\n"
                    "ITEM: BOX BOUNDS pp pp pp\n"
                    "0.0 10.0\n0.0 10.0\n0.0 10.0\n"
                    "ITEM: ATOMS id type x y z vx KE\n"
                    "1 1 1.0 2.0 3.0 0.5 1.25\n"
                    "2 2 4.0 5.0 6.0 -0.5 2.75\n");

    pu::DumpFileParser parser(tmp.path.string());
    const pu::ReadDumpFileSections sections =
      parser.readDumpFileSections(pu::ReadableDumpFileSections::EXTRA_ATOM);
    CHECK(sections.atoms.empty());
    CHECK(sections.boxes.empty());
    CHECK(sections.timesteps.empty());
    REQUIRE(sections.extraAtomsData.size() == 1);
    CHECK(sections.extraAtomsData[0].at("vx") ==
          std::vector<double>{ 0.5, -0.5 });
    CHECK(sections.extraAtomsData[0].at("KE") ==
          std::vector<double>{ 1.25, 2.75 });
  }

  SECTION("Triclinic BOX BOUNDS xy xz yz handling")
  {
    TempFileGuard zeroTilt("pylimer_test_dump_triclinic_zero.lammpstrj");
    zeroTilt.writeBinary("ITEM: TIMESTEP\n0\n"
                         "ITEM: NUMBER OF ATOMS\n1\n"
                         "ITEM: BOX BOUNDS xy xz yz pp pp pp\n"
                         "0.0 10.0 0.0\n"
                         "1.0 11.0 0.0\n"
                         "2.0 12.0 0.0\n"
                         "ITEM: ATOMS id type x y z\n"
                         "1 1 1.0 2.0 3.0\n");
    pu::DumpFileParser zeroParser(zeroTilt.path.string());
    const std::vector<pe::Box> boxes = zeroParser.readBoxes();
    REQUIRE(boxes.size() == 1);
    CHECK(boxes[0].getLx() == Catch::Approx(10.0));
    CHECK(boxes[0].getLy() == Catch::Approx(10.0));
    CHECK(boxes[0].getLz() == Catch::Approx(10.0));
    CHECK(zeroParser.readAtoms()[0].size() == 1);

    TempFileGuard nonzeroTilt("pylimer_test_dump_triclinic_nonzero.lammpstrj");
    nonzeroTilt.writeBinary("ITEM: TIMESTEP\n0\n"
                            "ITEM: NUMBER OF ATOMS\n1\n"
                            "ITEM: BOX BOUNDS xy xz yz pp pp pp\n"
                            "0.0 10.0 1.5\n"
                            "-0.5 9.5 0.0\n"
                            "0.0 10.0 0.5\n"
                            "ITEM: ATOMS id type xs ys zs\n"
                            "1 1 0.5 0.5 0.5\n");
    pu::DumpFileParser nonzeroParser(nonzeroTilt.path.string());
    const std::vector<pe::Box> triBoxes = nonzeroParser.readBoxes();
    REQUIRE(triBoxes.size() == 1);
    CHECK(triBoxes[0].getLowX() == Catch::Approx(0.0));
    CHECK(triBoxes[0].getHighX() == Catch::Approx(8.5));
    CHECK(triBoxes[0].getLowY() == Catch::Approx(-0.5));
    CHECK(triBoxes[0].getHighY() == Catch::Approx(9.0));
    CHECK(triBoxes[0].getTiltXY() == Catch::Approx(1.5));
    CHECK(triBoxes[0].getTiltYZ() == Catch::Approx(0.5));
    const std::vector<std::vector<pe::Atom>> triAtoms =
      nonzeroParser.readAtoms();
    REQUIRE(triAtoms.size() == 1);
    REQUIRE(triAtoms[0].size() == 1);
    const Eigen::Vector3d expectedCart =
      triBoxes[0].fromFractional(Eigen::Vector3d(0.5, 0.5, 0.5));
    CHECK(triAtoms[0][0].getCoordinates().isApprox(expectedCart, 1e-12));

    TempFileGuard invalidBounds(
      "pylimer_test_dump_triclinic_invalid.lammpstrj");
    invalidBounds.writeBinary("ITEM: TIMESTEP\n0\n"
                              "ITEM: NUMBER OF ATOMS\n1\n"
                              "ITEM: BOX BOUNDS xy xz yz pp pp pp\n"
                              "0.0 1.0 2.0\n"
                              "0.0 10.0 0.0\n"
                              "0.0 10.0 0.0\n"
                              "ITEM: ATOMS id type x y z\n"
                              "1 1 0.5 0.5 0.5\n");
    pu::DumpFileParser invalidParser(invalidBounds.path.string());
    CHECK_THROWS_AS(invalidParser.readBoxes(), std::invalid_argument);
  }

  SECTION("Reopen cleanly after finish(), frame-ranged reads, and Rule of 5")
  {
    TempFileGuard tmp("pylimer_test_dump_ranged_and_reopen.lammpstrj");
    tmp.writeBinary("ITEM: TIMESTEP\n100\n"
                    "ITEM: NUMBER OF ATOMS\n1\n"
                    "ITEM: BOX BOUNDS pp pp pp\n"
                    "0.0 10.0\n0.0 10.0\n0.0 10.0\n"
                    "ITEM: ATOMS id type x y z\n"
                    "1 1 1.0 2.0 3.0\n"
                    "ITEM: TIMESTEP\n200\n"
                    "ITEM: NUMBER OF ATOMS\n1\n"
                    "ITEM: BOX BOUNDS pp pp pp\n"
                    "0.0 20.0\n0.0 20.0\n0.0 20.0\n"
                    "ITEM: ATOMS id type x y z\n"
                    "1 1 4.0 5.0 6.0\n"
                    "ITEM: TIMESTEP\n300\n"
                    "ITEM: NUMBER OF ATOMS\n1\n"
                    "ITEM: BOX BOUNDS pp pp pp\n"
                    "0.0 30.0\n0.0 30.0\n0.0 30.0\n"
                    "ITEM: ATOMS id type x y z\n"
                    "1 1 7.0 8.0 9.0\n");

    pu::DumpFileParser parser(tmp.path.string());
    parser.read(); // calls finish()
    CHECK(parser.readTimeSteps() == std::vector<int64_t>{ 100, 200, 300 });
    const std::vector<std::vector<pe::Atom>> allAtoms = parser.readAtoms();
    REQUIRE(allAtoms.size() == 3);

    pu::DumpFileParser lazyParser(tmp.path.string());
    lazyParser.finish();
    CHECK(lazyParser.getValuesForAt<long int>(2, "TIMESTEP", 0) ==
          std::vector<long int>{ 300 });
    CHECK(lazyParser.getValuesForAt<double>(1, "ATOMS", "x") ==
          std::vector<double>{ 4.0 });

    // Frame-ranged readDumpFileSections
    const pu::ReadDumpFileSections fullSections =
      lazyParser.readDumpFileSections(pu::ReadableDumpFileSections::TIMESTEP |
                                      pu::ReadableDumpFileSections::BOX |
                                      pu::ReadableDumpFileSections::ATOM);
    const pu::ReadDumpFileSections midSections =
      lazyParser.readDumpFileSections(pu::ReadableDumpFileSections::TIMESTEP |
                                        pu::ReadableDumpFileSections::BOX |
                                        pu::ReadableDumpFileSections::ATOM,
                                      1,
                                      2);
    CHECK(midSections.timesteps == std::vector<int64_t>{ 200, 300 });
    REQUIRE(midSections.boxes.size() == 2);
    CHECK(midSections.boxes[0].getLx() == Catch::Approx(20.0));
    CHECK(midSections.boxes[1].getLx() == Catch::Approx(30.0));
    REQUIRE(midSections.atoms.size() == 2);
    CHECK(midSections.atoms[0][0] == fullSections.atoms[1][0]);
    CHECK(midSections.atoms[1][0] == fullSections.atoms[2][0]);

    const pu::ReadDumpFileSections zeroRange = lazyParser.readDumpFileSections(
      pu::ReadableDumpFileSections::TIMESTEP, 1, 0);
    CHECK(zeroRange.timesteps.empty());
    SECTION("Invalid frame ranges throw")
    {
      size_t startIdx = 0;
      size_t count = 0;
      std::tie(startIdx, count) =
        GENERATE(table<size_t, size_t>({ { 3, 1 }, { 2, 2 } }));
      CAPTURE(startIdx, count);
      CHECK_THROWS_AS(
        lazyParser.readDumpFileSections(
          pu::ReadableDumpFileSections::TIMESTEP, startIdx, count),
        std::invalid_argument);
    }

    // Move construction, move assignment, copy construction, copy assignment
    pu::DumpFileParser movedConstructed(std::move(lazyParser));
    CHECK(movedConstructed.getLength() == 3);
    CHECK(movedConstructed.readTimeSteps() ==
          std::vector<int64_t>{ 100, 200, 300 });

    pu::DumpFileParser movedAssigned;
    movedAssigned = std::move(movedConstructed);
    CHECK(movedAssigned.getLength() == 3);
    CHECK(movedAssigned.getValuesForAt<double>(0, "ATOMS", "x") ==
          std::vector<double>{ 1.0 });

    pu::DumpFileParser copiedConstructed(movedAssigned);
    pu::DumpFileParser copiedAssigned;
    copiedAssigned = copiedConstructed;
    CHECK(copiedConstructed.readTimeSteps() ==
          std::vector<int64_t>{ 100, 200, 300 });
    CHECK(copiedAssigned.getValuesForAt<double>(2, "ATOMS", "z") ==
          std::vector<double>{ 9.0 });
  }
}

TEST_CASE("DataFileParser handles boundary cases",
          "[utils][DataFileParser][io]")
{
  SECTION("CRLF vs LF equivalence with comments, tabs, and all sections")
  {
    const std::string lfContent = "LAMMPS data file comment\n"
                                  "\n"
                                  "3 atoms # total atoms\n"
                                  "2 bonds\n"
                                  "1 angles\n"
                                  "0 dihedrals\n"
                                  "2 atom types\n"
                                  "1 bond types\n"
                                  "1 angle types\n"
                                  "\n"
                                  "-5.0 5.0 xlo xhi # x bounds\n"
                                  "0.0 1.0e1 ylo yhi\n"
                                  "-2.5 7.5 zlo zhi\n"
                                  "\n"
                                  "Masses # bead masses\n"
                                  "\n"
                                  "1 1.0 # type 1\n"
                                  "2\t2.5 # type 2\n"
                                  "\n"
                                  "Atoms # bond\n"
                                  "\n"
                                  "1 1 1 0.5 1.5 2.5 0 1 -1\n"
                                  "2\t1\t2\t1.5\t2.5\t3.5\t1\t0\t0\n"
                                  "3 2 1 -1.0 0.0 4.0 0 0 1\n"
                                  "\n"
                                  "Velocities # out of atom-id order\n"
                                  "\n"
                                  "3 0.3 0.6 0.9\n"
                                  "1 0.1 0.2 0.3\n"
                                  "2 0.2 0.4 0.6\n"
                                  "\n"
                                  "Bonds\n"
                                  "\n"
                                  "1 1 1 2\n"
                                  "2 1 2 3\n"
                                  "\n"
                                  "Angles\n"
                                  "\n"
                                  "1 1 1 2 3\n";

    std::string crlfContent;
    crlfContent.reserve(lfContent.size() + 64);
    for (const char c : lfContent) {
      if (c == '\n') {
        crlfContent.push_back('\r');
      }
      crlfContent.push_back(c);
    }

    TempFileGuard lfTmp("pylimer_test_data_lf.out");
    TempFileGuard crlfTmp("pylimer_test_data_crlf.out");
    lfTmp.writeBinary(lfContent);
    crlfTmp.writeBinary(crlfContent);

    pu::DataFileParser lfParser;
    pu::DataFileParser crlfParser;
    lfParser.read(lfTmp.path.string());
    crlfParser.read(crlfTmp.path.string());

    CHECK(crlfParser.getNrOfAtoms() == 3);
    CHECK(crlfParser.getNrOfBonds() == 2);
    CHECK(crlfParser.getNrOfAngles() == 1);
    CHECK(crlfParser.getNrOfDihedralAngles() == 0);
    CHECK(crlfParser.getLowX() == Catch::Approx(-5.0));
    CHECK(crlfParser.getHighX() == Catch::Approx(5.0));
    CHECK(crlfParser.getLx() == Catch::Approx(10.0));
    CHECK(crlfParser.getLy() == Catch::Approx(10.0));
    CHECK(crlfParser.getLz() == Catch::Approx(10.0));

    CHECK(crlfParser.getAtomIds() == lfParser.getAtomIds());
    CHECK(crlfParser.getMoleculeIds() == lfParser.getMoleculeIds());
    CHECK(crlfParser.getAtomTypes() == lfParser.getAtomTypes());
    CHECK(crlfParser.getAtomX() == lfParser.getAtomX());
    CHECK(crlfParser.getAtomY() == lfParser.getAtomY());
    CHECK(crlfParser.getAtomZ() == lfParser.getAtomZ());
    CHECK(crlfParser.getAtomNx() == lfParser.getAtomNx());
    CHECK(crlfParser.getAtomNy() == lfParser.getAtomNy());
    CHECK(crlfParser.getAtomNz() == lfParser.getAtomNz());
    CHECK(crlfParser.getMasses() == lfParser.getMasses());
    CHECK(crlfParser.getBondFrom() == lfParser.getBondFrom());
    CHECK(crlfParser.getBondTo() == lfParser.getBondTo());
    CHECK(crlfParser.getAngleFrom() == lfParser.getAngleFrom());
    CHECK(crlfParser.getAngleVia() == lfParser.getAngleVia());
    CHECK(crlfParser.getAngleTo() == lfParser.getAngleTo());
    // Velocities must be reordered to match atomIds [1, 2, 3]
    CHECK(crlfParser.getAdditionalAtomData().at("vx") ==
          std::vector<double>{ 0.1, 0.2, 0.3 });
    CHECK(crlfParser.getAdditionalAtomData().at("vy") ==
          std::vector<double>{ 0.2, 0.4, 0.6 });
    CHECK(crlfParser.getAdditionalAtomData().at("vz") ==
          std::vector<double>{ 0.3, 0.6, 0.9 });
  }

  SECTION("No trailing newline at EOF, zero bonds, and explicit atom style")
  {
    TempFileGuard tmp("pylimer_test_data_no_eof_nl.out");
    tmp.writeBinary("Header\r\n"
                    "2 atoms\r\n"
                    "1 atom types\r\n"
                    "0.0 5.0 xlo xhi\r\n"
                    "0.0 5.0 ylo yhi\r\n"
                    "0.0 5.0 zlo zhi\r\n"
                    "\r\n"
                    "Masses\r\n"
                    "\r\n"
                    "1 1.0\r\n"
                    "\r\n"
                    "Atoms\r\n"
                    "\r\n"
                    "1 1 0.1 0.2 0.3 0 0 0\r\n"
                    "2 1 1.1 1.2 1.3 0 0 0");

    pu::DataFileParser parser;
    parser.read(tmp.path.string(), pu::AtomStyle::ATOMIC);
    CHECK(parser.getNrOfAtoms() == 2);
    CHECK(parser.getNrOfBonds() == 0);
    CHECK(parser.getAtomIds() == std::vector<int64_t>{ 1, 2 });
    CHECK(parser.getAtomX() == std::vector<double>{ 0.1, 1.1 });
  }

  SECTION("Malformed and truncated data files throw descriptive errors")
  {
    std::string filename;
    std::string content;
    std::tie(filename, content) = GENERATE(table<std::string, std::string>({
      { "pylimer_test_data_bad_mass.out",
        "Header\n1 atoms\n1 atom types\n"
        "0 1 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
        "Masses\n\n1 1.0 2.0\n\nAtoms\n\n1 1 1 0 0 0 0 0 0\n" },
      { "pylimer_test_data_trunc_atoms.out",
        "Header\n2 atoms\n1 atom types\n"
        "0 1 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
        "Masses\n\n1 1.0\n\nAtoms # atomic\n\n1 1 0 0 0 0 0 0\n" },
      { "pylimer_test_data_trunc_bonds.out",
        "Header\n2 atoms\n2 bonds\n1 atom types\n1 bond types\n"
        "0 1 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
        "Masses\n\n1 1.0\n\nAtoms # atomic\n\n"
        "1 1 0 0 0 0 0 0\n2 1 0 0 0 0 0 0\n\nBonds\n\n1 1 1 2\n" },
    }));
    CAPTURE(filename);

    TempFileGuard tmp(filename);
    tmp.writeBinary(content);
    pu::DataFileParser p;
    CHECK_THROWS_AS(p.read(tmp.path.string()), std::runtime_error);
  }

  SECTION("Auto-detected Atoms # style, optional Masses, section order, and "
          "parser reuse")
  {
    TempFileGuard autoFullTmp("pylimer_test_data_autofull.out");
    autoFullTmp.writeBinary(
      "Title mentioning 999 atoms and Masses keyword\n"
      "2 atoms\n"
      "0 bonds\n"
      "1 angles\n"
      "1 atom types\n"
      "1 angle types\n"
      "-5.0 5.0 xlo xhi\n"
      "-5.0 5.0 ylo yhi\n"
      "-5.0 5.0 zlo zhi\n\n"
      "Pair Coeffs # lj/cut\n\n"
      "1 1.0 1.0\n\n"
      "Velocities\n\n"
      "2 0.4 0.5 0.6\n"
      "1 0.1 0.2 0.3\n\n"
      "# Bonds in a comment must not trigger bond parsing\n"
      "Bonds\n\n"
      "Atoms # full\n\n"
      "1 10 1 -0.5 1.0 2.0 3.0\n"
      "2 10 1 +0.5 -1.0 -2.0 -3.0\n\n"
      "Angles\n\n"
      "7 1 1 2 1\n");

    pu::DataFileParser parser;
    // Default atomStyle is ANGLE, so # full auto-detection must kick in
    parser.read(autoFullTmp.path.string());
    REQUIRE(parser.getNrOfAtoms() == 2);
    CHECK(parser.getNrOfBonds() == 0);
    CHECK(parser.getBondIds().empty());
    REQUIRE(parser.getNrOfAngles() == 1);
    CHECK(parser.getAngleIds() == std::vector<int64_t>{ 7 });
    CHECK(parser.getMoleculeIds() == std::vector<int>{ 10, 10 });
    CHECK(parser.getAdditionalAtomData().at("charge") ==
          std::vector<double>{ -0.5, 0.5 });
    CHECK(parser.getAtomNx() == std::vector<int>{ 0, 0 });
    CHECK(parser.getAdditionalAtomData().at("vx") ==
          std::vector<double>{ 0.1, 0.4 });

    // Reusing the same parser instance must reset all previous state
    TempFileGuard hybridTmp("pylimer_test_data_hybrid.out");
    hybridTmp.writeBinary("Hybrid data file\n"
                          "1 atoms\n"
                          "1 atom types\n"
                          "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                          "Masses\n\n1 1.0\n\n"
                          "Atoms # hybrid bond edpd\n\n"
                          "5 1 1.0 2.0 3.0 7 300.0 1.25\n");

    parser.read(hybridTmp.path.string());
    REQUIRE(parser.getNrOfAtoms() == 1);
    CHECK(parser.getNrOfAngles() == 0);
    CHECK(parser.getAngleIds().empty());
    CHECK(parser.getAtomIds() == std::vector<int64_t>{ 5 });
    CHECK(parser.getMoleculeIds() == std::vector<int>{ 7 });
    CHECK(parser.getAtomNx() == std::vector<int>{ 0 });
    CHECK(parser.getAdditionalAtomData().find("charge") ==
          parser.getAdditionalAtomData().end());
    CHECK(parser.getAdditionalAtomData().at("edpd_temp") ==
          std::vector<double>{ 300.0 });
    CHECK(parser.getAdditionalAtomData().at("edpd_cv") ==
          std::vector<double>{ 1.25 });
  }

  SECTION("Hybrid atom styles follow LAMMPS spec across combinations and "
          "orderings")
  {
    pu::DataFileParser parser;

    // 1. Sub-style order matters: hybrid edpd bond puts edpd fields BEFORE mol
    TempFileGuard edpdBondTmp("pylimer_test_hybrid_edpd_bond.out");
    edpdBondTmp.writeBinary("Hybrid edpd bond\n"
                            "2 atoms\n"
                            "1 atom types\n"
                            "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                            "Atoms # hybrid edpd bond\n\n"
                            "1 1 1.0 2.0 3.0 310.5 2.5 42 1 -1 2\n"
                            "2 1 4.0 5.0 6.0 295.0 1.75 43\n");
    parser.read(edpdBondTmp.path.string());
    REQUIRE(parser.getNrOfAtoms() == 2);
    CHECK(parser.getAtomIds() == std::vector<int64_t>{ 1, 2 });
    CHECK(parser.getMoleculeIds() == std::vector<int>{ 42, 43 });
    CHECK(parser.getAdditionalAtomData().at("edpd_temp") ==
          std::vector<double>{ 310.5, 295.0 });
    CHECK(parser.getAdditionalAtomData().at("edpd_cv") ==
          std::vector<double>{ 2.5, 1.75 });
    CHECK(parser.getAtomNx() == std::vector<int>{ 1, 0 });
    CHECK(parser.getAtomNy() == std::vector<int>{ -1, 0 });
    CHECK(parser.getAtomNz() == std::vector<int>{ 2, 0 });

    // 2. Deduplication of overlapping fields: dipole + full vs full + dipole
    SECTION("Deduplication of overlapping fields: dipole + full vs full + "
            "dipole")
    {
      std::string filename;
      std::string styleLine;
      std::string atomLine;
      std::tie(filename, styleLine, atomLine) =
        GENERATE(table<std::string, std::string, std::string>({
          { "pylimer_test_hybrid_dipole_full.out",
            "Atoms # hybrid dipole full\n\n",
            "10 2 0.1 0.2 0.3 -0.75 1.1 2.2 3.3 99\n" },
          { "pylimer_test_hybrid_full_dipole.out",
            "Atoms # hybrid full dipole\n\n",
            "10 2 0.1 0.2 0.3 99 -0.75 1.1 2.2 3.3\n" },
        }));
      CAPTURE(filename);

      TempFileGuard tmp(filename);
      tmp.writeBinary("Hybrid dipole/full\n"
                      "1 atoms\n"
                      "1 atom types\n"
                      "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n" +
                      styleLine + atomLine);
      parser.read(tmp.path.string());
      REQUIRE(parser.getNrOfAtoms() == 1);
      CHECK(parser.getAtomIds() == std::vector<int64_t>{ 10 });
      CHECK(parser.getAtomTypes() == std::vector<int>{ 2 });
      CHECK(parser.getMoleculeIds() == std::vector<int>{ 99 });
      CHECK(parser.getAdditionalAtomData().at("charge") ==
            std::vector<double>{ -0.75 });
      CHECK(parser.getAdditionalAtomData().at("mux") ==
            std::vector<double>{ 1.1 });
      CHECK(parser.getAdditionalAtomData().at("muy") ==
            std::vector<double>{ 2.2 });
      CHECK(parser.getAdditionalAtomData().at("muz") ==
            std::vector<double>{ 3.3 });
    }

    // 3. 4 sub-styles (more than 2!), deduplicating charge, with Velocities
    TempFileGuard multiHybridTmp("pylimer_test_hybrid_4styles.out");
    multiHybridTmp.writeBinary(
      "Hybrid 4 sub-styles\n"
      "1 atoms\n"
      "1 atom types\n"
      "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
      "Atoms # hybrid molecular charge sphere dipole\n\n"
      "3 1 1.5 2.5 3.5 7 0.5 2.0 1.25 0.1 0.2 0.3 -1 0 1\n\n"
      "Velocities\n\n"
      "3 0.5 -0.5 0.25 0.01 0.02 0.03\n");
    parser.read(multiHybridTmp.path.string());
    REQUIRE(parser.getNrOfAtoms() == 1);
    CHECK(parser.getMoleculeIds() == std::vector<int>{ 7 });
    CHECK(parser.getAdditionalAtomData().at("charge") ==
          std::vector<double>{ 0.5 });
    CHECK(parser.getAdditionalAtomData().at("diameter") ==
          std::vector<double>{ 2.0 });
    CHECK(parser.getAdditionalAtomData().at("density") ==
          std::vector<double>{ 1.25 });
    CHECK(parser.getAdditionalAtomData().at("mux") ==
          std::vector<double>{ 0.1 });
    CHECK(parser.getAdditionalAtomData().at("muy") ==
          std::vector<double>{ 0.2 });
    CHECK(parser.getAdditionalAtomData().at("muz") ==
          std::vector<double>{ 0.3 });
    CHECK(parser.getAtomNx() == std::vector<int>{ -1 });
    CHECK(parser.getAtomNy() == std::vector<int>{ 0 });
    CHECK(parser.getAtomNz() == std::vector<int>{ 1 });
    CHECK(parser.getAdditionalAtomData().at("vx") ==
          std::vector<double>{ 0.5 });
    CHECK(parser.getAdditionalAtomData().at("vy") ==
          std::vector<double>{ -0.5 });
    CHECK(parser.getAdditionalAtomData().at("vz") ==
          std::vector<double>{ 0.25 });

    // 4. Explicit vector overload without header comment + bare "# hybrid"
    TempFileGuard noHeaderHybridTmp("pylimer_test_hybrid_no_header.out");
    noHeaderHybridTmp.writeBinary("Hybrid without header comment\n"
                                  "1 atoms\n"
                                  "1 atom types\n"
                                  "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                                  "Atoms\n\n"
                                  "3 1 1.5 2.5 3.5 7 0.5 2.0 1.25\n");
    parser.read(noHeaderHybridTmp.path.string(),
                { pu::AtomStyle::HYBRID,
                  pu::AtomStyle::MOLECULAR,
                  pu::AtomStyle::CHARGE,
                  pu::AtomStyle::SPHERE });
    CHECK(parser.getMoleculeIds() == std::vector<int>{ 7 });
    CHECK(parser.getAdditionalAtomData().at("charge") ==
          std::vector<double>{ 0.5 });
    CHECK(parser.getAdditionalAtomData().at("diameter") ==
          std::vector<double>{ 2.0 });
    CHECK(parser.getAdditionalAtomData().at("density") ==
          std::vector<double>{ 1.25 });

    // UniverseSequence supports >3 styles (HYBRID + 3 sub-styles)
    pe::UniverseSequence hybridSeq;
    hybridSeq.setDataFileAtomStyle({ pu::AtomStyle::HYBRID,
                                     pu::AtomStyle::MOLECULAR,
                                     pu::AtomStyle::CHARGE,
                                     pu::AtomStyle::SPHERE });
    hybridSeq.initializeFromDataSequence({ noHeaderHybridTmp.path.string() });
    pe::Universe hybridUniv = hybridSeq.atIndex(0);
    REQUIRE(hybridUniv.getNrOfAtoms() == 1);
    CHECK(hybridUniv.getAtom(3).getProperty("diameter") == Catch::Approx(2.0));
    CHECK(hybridUniv.getAtom(3).getProperty("charge") == Catch::Approx(0.5));

    // Bare "Atoms # hybrid" preserves caller-supplied sub-styles
    TempFileGuard bareHybridTmp("pylimer_test_hybrid_bare.out");
    bareHybridTmp.writeBinary("Hybrid bare header\n"
                              "1 atoms\n"
                              "1 atom types\n"
                              "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                              "Atoms # hybrid\n\n"
                              "1 1 0.0 0.0 0.0 5 1.5 0.8\n");
    parser.read(bareHybridTmp.path.string(),
                pu::AtomStyle::HYBRID,
                pu::AtomStyle::BOND,
                pu::AtomStyle::SPHERE);
    CHECK(parser.getMoleculeIds() == std::vector<int>{ 5 });
    CHECK(parser.getAdditionalAtomData().at("diameter") ==
          std::vector<double>{ 1.5 });
    CHECK(parser.getAdditionalAtomData().at("density") ==
          std::vector<double>{ 0.8 });

    // 5. Single sub-style ("hybrid bond") and atomic + charge (no molecule-ID)
    TempFileGuard singleSubTmp("pylimer_test_hybrid_single.out");
    singleSubTmp.writeBinary("Hybrid single sub-style\n"
                             "1 atoms\n"
                             "1 atom types\n"
                             "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                             "Atoms # hybrid bond\n\n"
                             "1 2 4.0 5.0 6.0 17\n");
    parser.read(singleSubTmp.path.string());
    CHECK(parser.getAtomTypes() == std::vector<int>{ 2 });
    CHECK(parser.getAtomX() == std::vector<double>{ 4.0 });
    CHECK(parser.getMoleculeIds() == std::vector<int>{ 17 });

    TempFileGuard atomicChargeTmp("pylimer_test_hybrid_atomic_charge.out");
    atomicChargeTmp.writeBinary(
      "Hybrid atomic charge\n"
      "1 atoms\n"
      "1 atom types\n"
      "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
      "Atoms # hybrid atomic charge # trailing note\n\n"
      "1 1 0.0 1.0 2.0 -1.25\n");
    parser.read(atomicChargeTmp.path.string());
    CHECK(parser.getMoleculeIds() == std::vector<int>{ 0 });
    CHECK(parser.getAdditionalAtomData().at("charge") ==
          std::vector<double>{ -1.25 });

    // 6. Sub-styles with arguments in header: tdpd N, body args, template arg
    TempFileGuard tdpdHybridTmp("pylimer_test_hybrid_tdpd3.out");
    tdpdHybridTmp.writeBinary("Hybrid bond tdpd 3\n"
                              "1 atoms\n"
                              "1 atom types\n"
                              "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                              "Atoms # hybrid bond tdpd 3\n\n"
                              "1 1 0.0 0.0 0.0 11 0.1 0.2 0.3\n");
    parser.read(tdpdHybridTmp.path.string());
    CHECK(parser.getMoleculeIds() == std::vector<int>{ 11 });
    CHECK(parser.getAdditionalAtomData().at("cc1") ==
          std::vector<double>{ 0.1 });
    CHECK(parser.getAdditionalAtomData().at("cc2") ==
          std::vector<double>{ 0.2 });
    CHECK(parser.getAdditionalAtomData().at("cc3") ==
          std::vector<double>{ 0.3 });

    TempFileGuard bodyHybridTmp("pylimer_test_hybrid_body_args.out");
    bodyHybridTmp.writeBinary("Hybrid body with args\n"
                              "1 atoms\n"
                              "1 atom types\n"
                              "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                              "Atoms # hybrid body nparticle 2 2 charge\n\n"
                              "1 1 1.0 2.0 3.0 1 4.5 -0.25\n");
    parser.read(bodyHybridTmp.path.string());
    CHECK(parser.getAdditionalAtomData().at("bodyflag") ==
          std::vector<double>{ 1.0 });
    CHECK(parser.getAdditionalAtomData().at("mass") ==
          std::vector<double>{ 4.5 });
    CHECK(parser.getAdditionalAtomData().at("charge") ==
          std::vector<double>{ -0.25 });

    TempFileGuard templateHybridTmp("pylimer_test_hybrid_template_args.out");
    templateHybridTmp.writeBinary("Hybrid template with args\n"
                                  "1 atoms\n"
                                  "1 atom types\n"
                                  "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                                  "Atoms # hybrid template mymol full\n\n"
                                  "1 1 1.0 2.0 3.0 8 2 4 0.75\n");
    parser.read(templateHybridTmp.path.string());
    CHECK(parser.getMoleculeIds() == std::vector<int>{ 8 });
    CHECK(parser.getAdditionalAtomData().at("template_index") ==
          std::vector<double>{ 2.0 });
    CHECK(parser.getAdditionalAtomData().at("template_atom") ==
          std::vector<double>{ 4.0 });
    CHECK(parser.getAdditionalAtomData().at("charge") ==
          std::vector<double>{ 0.75 });

    // 7. Invalid hybrid specifications throw descriptive errors
    CHECK_THROWS_AS(parser.read(bareHybridTmp.path.string()),
                    std::invalid_argument);
    CHECK_THROWS_AS(
      parser.read(
        noHeaderHybridTmp.path.string(),
        { pu::AtomStyle::HYBRID, pu::AtomStyle::HYBRID, pu::AtomStyle::BOND }),
      std::invalid_argument);
    TempFileGuard unknownSubTmp("pylimer_test_hybrid_unknown.out");
    unknownSubTmp.writeBinary("Hybrid unknown sub-style\n"
                              "1 atoms\n"
                              "1 atom types\n"
                              "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                              "Atoms # hybrid bond nonexistent_style\n\n"
                              "1 1 0.0 0.0 0.0 1\n");
    CHECK_THROWS_AS(parser.read(unknownSubTmp.path.string()),
                    std::invalid_argument);
  }

  SECTION("Direct Dihedrals parsing, standalone tdpd, missing sections, "
          "trailing tokens, and triclinic tilt headers")
  {
    pu::DataFileParser parser;

    // 1. Direct Dihedrals parsing
    TempFileGuard dihedralsTmp("pylimer_test_data_dihedrals.out");
    dihedralsTmp.writeBinary("Dihedrals test\n"
                             "4 atoms\n"
                             "3 bonds\n"
                             "2 angles\n"
                             "1 dihedrals\n"
                             "1 atom types\n"
                             "1 bond types\n"
                             "1 angle types\n"
                             "2 dihedral types\n"
                             "0 10 xlo xhi\n"
                             "0 10 ylo yhi\n"
                             "0 10 zlo zhi\n\n"
                             "Atoms # atomic\n\n"
                             "1 1 0.0 0.0 0.0\n"
                             "2 1 1.0 0.0 0.0\n"
                             "3 1 2.0 0.0 0.0\n"
                             "4 1 3.0 0.0 0.0\n\n"
                             "Bonds\n\n"
                             "1 1 1 2\n"
                             "2 1 2 3\n"
                             "3 1 3 4\n\n"
                             "Angles\n\n"
                             "1 1 1 2 3\n"
                             "2 1 2 3 4\n\n"
                             "Dihedrals\n\n"
                             "11 2 1 2 3 4\n");
    parser.read(dihedralsTmp.path.string());
    CHECK(parser.getNrOfDihedralAngles() == 1);
    CHECK(parser.getNrOfDihedralAngleTypes() == 2);
    CHECK(parser.getDihedralAngleIds() == std::vector<int64_t>{ 11 });
    CHECK(parser.getDihedralAngleTypes() == std::vector<int>{ 2 });
    CHECK(parser.getDihedralAngleFrom() == std::vector<int64_t>{ 1 });
    CHECK(parser.getDihedralAngleVia1() == std::vector<int64_t>{ 2 });
    CHECK(parser.getDihedralAngleVia2() == std::vector<int64_t>{ 3 });
    CHECK(parser.getDihedralAngleTo() == std::vector<int64_t>{ 4 });

    // 2. Standalone tdpd with header count, invalid count, and custom default
    TempFileGuard tdpdHeaderTmp("pylimer_test_data_tdpd3.out");
    tdpdHeaderTmp.writeBinary("Standalone tdpd 3\n"
                              "2 atoms\n"
                              "1 atom types\n"
                              "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                              "Atoms # tdpd 3\n\n"
                              "1 1 0.0 0.0 0.0 0.1 0.2 0.3\n"
                              "2 1 1.0 1.0 1.0 0.4 0.5 0.6 1 -1 0\n");
    parser.read(tdpdHeaderTmp.path.string());
    CHECK(parser.getAdditionalAtomData().at("cc1") ==
          std::vector<double>{ 0.1, 0.4 });
    CHECK(parser.getAdditionalAtomData().at("cc2") ==
          std::vector<double>{ 0.2, 0.5 });
    CHECK(parser.getAdditionalAtomData().at("cc3") ==
          std::vector<double>{ 0.3, 0.6 });
    CHECK(parser.getAtomNx() == std::vector<int>{ 0, 1 });

    TempFileGuard badTdpdTmp("pylimer_test_data_tdpd_bad.out");
    badTdpdTmp.writeBinary("Invalid tdpd count\n"
                           "1 atoms\n"
                           "1 atom types\n"
                           "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                           "Atoms # tdpd -3\n\n"
                           "1 1 0.0 0.0 0.0 0.1 0.2\n");
    CHECK_THROWS_AS(parser.read(badTdpdTmp.path.string()),
                    std::invalid_argument);

    TempFileGuard tdpdNoHeaderCountTmp("pylimer_test_data_tdpd_no_n.out");
    tdpdNoHeaderCountTmp.writeBinary(
      "Standalone tdpd without header count\n"
      "1 atoms\n"
      "1 atom types\n"
      "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
      "Atoms # tdpd\n\n"
      "1 1 0.0 0.0 0.0 0.25 0.5 0.75\n");
    parser.read(tdpdNoHeaderCountTmp.path.string(), { pu::AtomStyle::TDPD }, 3);
    CHECK(parser.getAdditionalAtomData().at("cc1") ==
          std::vector<double>{ 0.25 });
    CHECK(parser.getAdditionalAtomData().at("cc2") ==
          std::vector<double>{ 0.5 });
    CHECK(parser.getAdditionalAtomData().at("cc3") ==
          std::vector<double>{ 0.75 });
    CHECK_THROWS_AS(parser.read(tdpdNoHeaderCountTmp.path.string(),
                                { pu::AtomStyle::TDPD },
                                0),
                    std::invalid_argument);

    // 3 & 4. Missing sections when header declares > 0, and trailing extra
    // tokens on Bonds, Angles, Dihedrals, Velocities, bounds
    SECTION("Missing sections and trailing tokens throw std::runtime_error")
    {
      std::string filename;
      std::string content;
      std::tie(filename, content) = GENERATE(table<std::string, std::string>({
        { "pylimer_test_missing_bonds.out",
          "Missing bonds section\n"
          "2 atoms\n1 bonds\n1 atom types\n1 bond types\n"
          "0 1 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
          "Atoms # atomic\n\n1 1 0 0 0\n2 1 0 0 0\n" },
        { "pylimer_test_missing_angles.out",
          "Missing angles section\n"
          "3 atoms\n1 angles\n1 atom types\n1 angle types\n"
          "0 1 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
          "Atoms # atomic\n\n1 1 0 0 0\n2 1 0 0 0\n3 1 0 0 0\n" },
        { "pylimer_test_missing_dihedrals.out",
          "Missing dihedrals section\n"
          "4 atoms\n1 dihedrals\n1 atom types\n1 dihedral types\n"
          "0 1 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
          "Atoms # atomic\n\n1 1 0 0 0\n2 1 0 0 0\n3 1 0 0 0\n4 1 0 0 0\n" },
        { "pylimer_test_extra_bond_tok.out",
          "Extra token on bond\n"
          "2 atoms\n1 bonds\n1 atom types\n1 bond types\n"
          "0 1 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
          "Atoms # atomic\n\n1 1 0 0 0\n2 1 0 0 0\n\n"
          "Bonds\n\n1 1 1 2 99\n" },
        { "pylimer_test_extra_angle_tok.out",
          "Extra token on angle\n"
          "3 atoms\n1 angles\n1 atom types\n1 angle types\n"
          "0 1 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
          "Atoms # atomic\n\n1 1 0 0 0\n2 1 0 0 0\n3 1 0 0 0\n\n"
          "Angles\n\n1 1 1 2 3 99\n" },
        { "pylimer_test_extra_dihedral_tok.out",
          "Extra token on dihedral\n"
          "4 atoms\n1 dihedrals\n1 atom types\n1 dihedral types\n"
          "0 1 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
          "Atoms # atomic\n\n1 1 0 0 0\n2 1 0 0 0\n3 1 0 0 0\n4 1 0 0 0\n\n"
          "Dihedrals\n\n1 1 1 2 3 4 99\n" },
        { "pylimer_test_extra_vel_tok.out",
          "Extra token on velocity\n"
          "1 atoms\n1 atom types\n"
          "0 1 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
          "Atoms # atomic\n\n1 1 0 0 0\n\n"
          "Velocities\n\n1 0.1 0.2 0.3 0.4\n" },
        { "pylimer_test_extra_bounds_tok.out",
          "Extra token on bounds\n"
          "1 atoms\n1 atom types\n"
          "0 1 2 xlo xhi\n0 1 ylo yhi\n0 1 zlo zhi\n\n"
          "Atoms # atomic\n\n1 1 0 0 0\n" },
      }));
      CAPTURE(filename);

      TempFileGuard tmp(filename);
      tmp.writeBinary(content);
      CHECK_THROWS_AS(parser.read(tmp.path.string()), std::runtime_error);
    }

    // 5. Triclinic xy xz yz headers
    TempFileGuard zeroTiltTmp("pylimer_test_triclinic_zero.out");
    zeroTiltTmp.writeBinary("Zero triclinic tilt\n"
                            "1 atoms\n1 atom types\n"
                            "0 5 xlo xhi\n0 5 ylo yhi\n0 5 zlo zhi\n"
                            "0.0 0.0 0.0 xy xz yz\n\n"
                            "Atoms # atomic\n\n1 1 1.0 2.0 3.0\n");
    REQUIRE_NOTHROW(parser.read(zeroTiltTmp.path.string()));
    CHECK(parser.getLx() == Catch::Approx(5.0));

    TempFileGuard nonZeroTiltTmp("pylimer_test_triclinic_nonzero.out");
    nonZeroTiltTmp.writeBinary("Non-zero triclinic tilt\n"
                               "1 atoms\n1 atom types\n"
                               "0 5 xlo xhi\n0 5 ylo yhi\n0 5 zlo zhi\n"
                               "0.5 -0.25 0.75 xy xz yz\n\n"
                               "Atoms # atomic\n\n1 1 1.0 2.0 3.0\n");
    REQUIRE_NOTHROW(parser.read(nonZeroTiltTmp.path.string()));
    CHECK(parser.isTriclinic());
    CHECK(parser.getTiltXY() == Catch::Approx(0.5));
    CHECK(parser.getTiltXZ() == Catch::Approx(-0.25));
    CHECK(parser.getTiltYZ() == Catch::Approx(0.75));
    CHECK(parser.getBox() ==
          pe::Box(0.0, 5.0, 0.0, 5.0, 0.0, 5.0, 0.5, -0.25, 0.75));

    // DataFileWriter -> DataFileParser triclinic round-trip with moveIntoBox
    SECTION("DataFileWriter -> DataFileParser triclinic round-trip")
    {
      const double tilt = GENERATE(take(3, random(-3.0, 3.0)));
      CAPTURE(tilt);
      pe::Universe triUniverse(pe::Box(
        0.0, 10.0, 0.0, 10.0, 0.0, 10.0, tilt, -0.5 * tilt, 0.25 * tilt));
      triUniverse.addAtoms({ 1, 2 },
                           { 1, 2 },
                           { 1.0, 14.0 },
                           { 2.0, 13.0 },
                           { 3.0, 12.0 },
                           { 0, 1 },
                           { 0, -1 },
                           { 0, 0 });
      triUniverse.addBonds({ 1 }, { 2 });
      TempFileGuard triWriteTmp(
        "pylimer_test_triclinic_writer_rt.structure.out");
      pu::DataFileWriter triWriter(triUniverse);
      triWriter.configAtomStyle(pu::AtomStyle::ANGLE);
      triWriter.configMoveIntoBox(true);
      triWriter.writeToFile(triWriteTmp.path.string());
      pe::UniverseSequence triSeq;
      triSeq.initializeFromDataSequence({ { triWriteTmp.path.string() } });
      const pe::Universe triRead = triSeq.atIndex(0);
      CHECK(triRead.getBox().getCellMatrix().isApprox(
        triUniverse.getBox().getCellMatrix(), 1e-9));
      CHECK(triRead.getBox().getLowX() ==
            Catch::Approx(triUniverse.getBox().getLowX()));
      CHECK(triRead.getBox().getLowY() ==
            Catch::Approx(triUniverse.getBox().getLowY()));
      CHECK(triRead.getBox().getLowZ() ==
            Catch::Approx(triUniverse.getBox().getLowZ()));
      CHECK(triRead.getAtom(1)
              .getUnwrappedCoordinates(triRead.getBox())
              .isApprox(triUniverse.getAtom(1).getUnwrappedCoordinates(
                          triUniverse.getBox()),
                        1e-9));
      CHECK(triRead.getAtom(2)
              .getUnwrappedCoordinates(triRead.getBox())
              .isApprox(triUniverse.getAtom(2).getUnwrappedCoordinates(
                          triUniverse.getBox()),
                        1e-9));
    }

    // 6. Inverted box bounds rejected
    TempFileGuard invertedBoundsTmp("pylimer_test_inverted_bounds.out");
    invertedBoundsTmp.writeBinary(
      "Inverted bounds\n"
      "1 atoms\n1 atom types\n"
      "5.0 -1.0 xlo xhi\n0 5 ylo yhi\n0 5 zlo zhi\n\n"
      "Atoms # atomic\n\n1 1 1.0 2.0 3.0\n");
    CHECK_THROWS_AS(parser.read(invertedBoundsTmp.path.string()),
                    std::invalid_argument);

    // 7. Velocities before Atoms # sphere and deduplicated hybrid omega columns
    TempFileGuard velBeforeSphereTmp("pylimer_test_vel_before_sphere.out");
    velBeforeSphereTmp.writeBinary(
      "Velocities before sphere Atoms\n"
      "2 atoms\n1 atom types\n"
      "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
      "Velocities\n\n"
      "1 0.1 0.2 0.3 0.4 0.5 0.6\n"
      "2 -0.1 -0.2 -0.3 -0.4 -0.5 -0.6\n\n"
      "Atoms # sphere\n\n"
      "1 1 1.0 1.2 2.0 3.0 4.0\n"
      "2 1 1.0 1.2 5.0 6.0 7.0\n");
    REQUIRE_NOTHROW(parser.read(velBeforeSphereTmp.path.string()));
    CHECK(parser.getNrOfAtoms() == 2);
    REQUIRE(parser.getAdditionalAtomData().contains("vx"));
    CHECK(parser.getAdditionalAtomData().at("vx")[0] == Catch::Approx(0.1));

    TempFileGuard velBeforeHybridSphereTmp(
      "pylimer_test_vel_before_hybrid_sphere.out");
    velBeforeHybridSphereTmp.writeBinary(
      "Velocities before hybrid sphere bpm/sphere Atoms\n"
      "1 atoms\n1 atom types\n"
      "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
      "Velocities\n\n"
      "1 0.1 0.2 0.3 1.1 1.2 1.3\n\n"
      "Atoms # hybrid sphere bpm/sphere\n\n"
      "1 1 2.0 3.0 4.0 1.0 1.5 1\n");
    REQUIRE_NOTHROW(parser.read(velBeforeHybridSphereTmp.path.string()));
    CHECK(parser.getNrOfAtoms() == 1);

    // Wrong extra velocity column count before sphere must fail once style is
    // known
    TempFileGuard badVelBeforeSphereTmp(
      "pylimer_test_bad_vel_before_sphere.out");
    badVelBeforeSphereTmp.writeBinary(
      "Wrong velocity cols before sphere Atoms\n"
      "1 atoms\n1 atom types\n"
      "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
      "Velocities\n\n"
      "1 0.1 0.2 0.3 0.4\n\n"
      "Atoms # sphere\n\n"
      "1 1 1.0 1.2 2.0 3.0 4.0\n");
    CHECK_THROWS_AS(parser.read(badVelBeforeSphereTmp.path.string()),
                    std::runtime_error);
  }

  SECTION("DumpFileParser multi-coordinate columns, omitted sections, and "
          "box-less UniverseSequence")
  {
    // 1. Both xu/yu/zu and x/y/z + ix/iy/iz + duplicate extra column names
    TempFileGuard multiCoordDumpTmp("pylimer_test_multi_coord.lammpstrj");
    multiCoordDumpTmp.writeBinary(
      "ITEM: TIMESTEP\n0\n"
      "ITEM: NUMBER OF ATOMS\n1\n"
      "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
      "ITEM: ATOMS id type xu yu zu x y z ix iy iz c_dup c_dup\n"
      "1 1 11.5 -17.5 33.5 1.5 2.5 3.5 1 -2 3 42.0 99.0\n");
    pu::DumpFileParser multiParser(multiCoordDumpTmp.path.string());
    const pu::ReadDumpFileSections multiRes = multiParser.readDumpFileSections(
      pu::ReadableDumpFileSections::TIMESTEP |
      pu::ReadableDumpFileSections::BOX | pu::ReadableDumpFileSections::ATOM |
      pu::ReadableDumpFileSections::EXTRA_ATOM);
    REQUIRE(multiRes.atoms.size() == 1);
    REQUIRE(multiRes.atoms[0].size() == 1);
    CHECK(multiRes.atoms[0][0].getX() == Catch::Approx(1.5));
    CHECK(multiRes.atoms[0][0].getY() == Catch::Approx(2.5));
    CHECK(multiRes.atoms[0][0].getZ() == Catch::Approx(3.5));
    CHECK(multiRes.atoms[0][0].getNX() == 1);
    CHECK(multiRes.atoms[0][0].getNY() == -2);
    CHECK(multiRes.atoms[0][0].getNZ() == 3);
    REQUIRE(multiRes.extraAtomsData.size() == 1);
    REQUIRE(multiRes.extraAtomsData[0].contains("c_dup"));
    REQUIRE(multiRes.extraAtomsData[0].at("c_dup").size() == 1);
    CHECK(multiRes.extraAtomsData[0].at("c_dup")[0] == Catch::Approx(99.0));

    // 2. Both xs/ys/zs and x/y/z: later unscaled x/y/z must not be rescaled
    TempFileGuard scaledThenUnscaledTmp(
      "pylimer_test_scaled_then_unscaled.lammpstrj");
    scaledThenUnscaledTmp.writeBinary(
      "ITEM: TIMESTEP\n0\n"
      "ITEM: NUMBER OF ATOMS\n1\n"
      "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
      "ITEM: ATOMS id type xs ys zs x y z\n"
      "1 1 0.2 0.4 0.6 2.0 4.0 6.0\n");
    pu::DumpFileParser scaledThenUnscaledParser(
      scaledThenUnscaledTmp.path.string());
    const std::vector<std::vector<pe::Atom>> stuAtoms =
      scaledThenUnscaledParser.readAtoms();
    REQUIRE(stuAtoms.size() == 1);
    REQUIRE(stuAtoms[0].size() == 1);
    CHECK(stuAtoms[0][0].getX() == Catch::Approx(2.0));
    CHECK(stuAtoms[0][0].getY() == Catch::Approx(4.0));
    CHECK(stuAtoms[0][0].getZ() == Catch::Approx(6.0));

    // 3. Omitted NUMBER OF ATOMS across multiple frames + column-index getters
    // + forgetAt
    TempFileGuard noNumAtomsDumpTmp("pylimer_test_no_num_atoms.lammpstrj");
    noNumAtomsDumpTmp.writeBinary(
      "ITEM: TIMESTEP\n0\n"
      "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
      "ITEM: ATOMS id type x y z\n"
      "1 1 1.0 2.0 3.0\n"
      "2 1 4.0 5.0 6.0\n"
      "ITEM: TIMESTEP\n10\n"
      "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
      "ITEM: ATOMS id type x y z vz\n"
      "1 1 1.5 2.5 3.5 0.25\n"
      "2 1 4.5 5.5 6.5 -0.25\n");
    pu::DumpFileParser noNumAtomsParser(noNumAtomsDumpTmp.path.string());
    const std::vector<std::vector<pe::Atom>> noNumAtoms =
      noNumAtomsParser.readAtoms();
    REQUIRE(noNumAtoms.size() == 2);
    CHECK(noNumAtoms[0].size() == 2);
    CHECK(noNumAtoms[1].size() == 2);
    CHECK(noNumAtoms[1][0].getX() == Catch::Approx(1.5));

    noNumAtomsParser.read();
    CHECK(noNumAtomsParser.keyHasColumn("ATOMS", "vz"));
    noNumAtomsParser.forgetAt(0);
    CHECK(noNumAtomsParser.hasKey("ATOMS"));
    CHECK(noNumAtomsParser.getNumericValuesForAt(1, "ATOMS", 5)[0] ==
          Catch::Approx(0.25));
    CHECK(noNumAtomsParser.getStringValuesForAt(1, "ATOMS", 0)[1] == "2");

    // 4. Box-less dump trajectory with UniverseSequence methods
    TempFileGuard boxlessDataTmp("pylimer_test_boxless_init.data");
    boxlessDataTmp.writeBinary(
      "Initial data file with box\n"
      "2 atoms\n1 bonds\n1 atom types\n1 bond types\n"
      "0.0 10.0 xlo xhi\n0.0 10.0 ylo yhi\n0.0 10.0 zlo zhi\n\n"
      "Masses\n\n1 1.0\n\n"
      "Atoms # full\n\n"
      "1 1 1 0.0 1.0 2.0 3.0 0 0 0\n"
      "2 1 1 0.0 2.0 2.0 3.0 0 0 0\n\n"
      "Bonds\n\n1 1 1 2\n");
    TempFileGuard boxlessDumpTmp("pylimer_test_boxless_traj.lammpstrj");
    boxlessDumpTmp.writeBinary("ITEM: TIMESTEP\n0\n"
                               "ITEM: NUMBER OF ATOMS\n2\n"
                               "ITEM: ATOMS id type x y z\n"
                               "1 1 1.0 2.0 3.0\n"
                               "2 1 2.0 2.0 3.0\n"
                               "ITEM: TIMESTEP\n10\n"
                               "ITEM: NUMBER OF ATOMS\n2\n"
                               "ITEM: ATOMS id type x y z\n"
                               "1 1 2.0 2.0 3.0\n"
                               "2 1 4.0 2.0 3.0\n");

    pe::UniverseSequence seq;
    seq.initializeFromDumpFile(boxlessDataTmp.path.string(),
                               boxlessDumpTmp.path.string());
    REQUIRE(seq.getLength() == 2);
    const std::unordered_map<int64_t, double> msdAtoms =
      seq.computeMsdForAtoms({ 1, 2 }, 2, false, -1);
    CHECK(msdAtoms.at(10) == Catch::Approx(2.5));
    const std::unordered_map<int64_t, double> msdProps =
      seq.computeMsdForAtomProperties({ 1, 2 }, "x", "y", "z", 2, false, -1);
    CHECK(msdProps.at(10) == Catch::Approx(2.5));
    const std::vector<double> dists =
      seq.computeDistanceFromToAtoms({ 1 }, { 2 }, false);
    REQUIRE(dists.size() == 2);
    CHECK(dists[0] == Catch::Approx(1.0));
    CHECK(dists[1] == Catch::Approx(2.0));
    const std::vector<Eigen::Vector3d> vecs =
      seq.computeVectorFromToAtoms({ 1 }, { 2 }, false);
    REQUIRE(vecs.size() == 2);
    CHECK(vecs[1].x() == Catch::Approx(2.0));
    const std::unordered_map<int64_t, double> acf =
      seq.computeDistanceAutocorrelationFromToAtoms({ 1 }, { 2 }, 2, false);
    CHECK(acf.at(10) == Catch::Approx(2.0));
  }
}

TEST_CASE("DumpFileParser binary dumps, SoA reader, and large parallel IO",
          "[utils][DumpFileParser][DataFileParser][DataFileWriter][io]")
{
  auto writePod = [](std::string& out, const auto val) {
    const char* const bytes = reinterpret_cast<const char*>(&val);
    out.append(bytes, sizeof(val));
  };

  SECTION("Classic LAMMPS binary dump (.bin) multi-chunk and triclinic")
  {
    TempFileGuard binTmp("pylimer_test_classic_dump.bin");
    std::string payload;
    // Frame 0: orthogonal, 3 atoms in 2 chunks, size_one = 8
    writePod(payload, int64_t{ 100 });
    writePod(payload, int64_t{ 3 });
    writePod(payload, int32_t{ 0 }); // triclinic = 0
    for (int i = 0; i < 6; ++i) {
      writePod(payload, int32_t{ 0 });
    }
    writePod(payload, 0.0);
    writePod(payload, 10.0);
    writePod(payload, 1.0);
    writePod(payload, 11.0);
    writePod(payload, 2.0);
    writePod(payload, 12.0);
    writePod(payload, int32_t{ 8 }); // size_one
    writePod(payload, int32_t{ 2 }); // nchunk
    // chunk 0: 2 atoms (16 doubles)
    writePod(payload, int32_t{ 16 });
    const double atom1[8] = { 10.0, 1.0, 1.5, 2.5, 3.5, 0.0, 1.0, -1.0 };
    const double atom2[8] = { 20.0, 2.0, 4.5, 5.5, 6.5, 2.0, 0.0, 1.0 };
    for (const double v : atom1) {
      writePod(payload, v);
    }
    for (const double v : atom2) {
      writePod(payload, v);
    }
    // chunk 1: 1 atom (8 doubles)
    writePod(payload, int32_t{ 8 });
    const double atom3[8] = { 30.0, 1.0, 7.5, 8.5, 9.5, -1.0, -2.0, 0.0 };
    for (const double v : atom3) {
      writePod(payload, v);
    }

    // Frame 1: triclinic, 1 atom in 1 chunk, size_one = 5
    writePod(payload, int64_t{ 250 });
    writePod(payload, int64_t{ 1 });
    writePod(payload, int32_t{ 1 }); // triclinic = 1
    for (int i = 0; i < 6; ++i) {
      writePod(payload, int32_t{ 0 });
    }
    writePod(payload, 0.0);
    writePod(payload, 10.0);
    writePod(payload, -0.5);
    writePod(payload, 9.5);
    writePod(payload, 0.0);
    writePod(payload, 10.0);
    writePod(payload, 1.5); // xy
    writePod(payload, 0.0); // xz
    writePod(payload, 0.5); // yz
    writePod(payload, int32_t{ 5 });
    writePod(payload, int32_t{ 1 });
    writePod(payload, int32_t{ 5 });
    const double f1Atom[5] = { 10.0, 2.0, 2.25, 3.25, 4.25 };
    for (const double v : f1Atom) {
      writePod(payload, v);
    }

    binTmp.writeBinary(payload);

    pu::DumpFileParser parser(binTmp.path.string());
    CHECK(parser.isBinaryFile());
    REQUIRE(parser.getNrOfFrames() == 2);
    CHECK(parser.getTimesteps() == std::vector<int64_t>{ 100, 250 });

    const std::vector<pe::Box> boxes = parser.readBoxes();
    REQUIRE(boxes.size() == 2);
    CHECK(boxes[0].getLx() == Catch::Approx(10.0));
    CHECK(boxes[1].getLowX() == Catch::Approx(0.0));
    CHECK(boxes[1].getHighX() == Catch::Approx(8.5));
    CHECK(boxes[1].getLowY() == Catch::Approx(-0.5));
    CHECK(boxes[1].getHighY() == Catch::Approx(9.0));
    CHECK(boxes[1].getTiltXY() == Catch::Approx(1.5));

    const std::vector<std::vector<pe::Atom>> atoms = parser.readAtoms();
    REQUIRE(atoms.size() == 2);
    REQUIRE(atoms[0].size() == 3);
    CHECK(atoms[0][0].getId() == 10);
    CHECK(atoms[0][0].getNY() == 1);
    CHECK(atoms[0][2].getId() == 30);
    CHECK(atoms[0][2].getNX() == -1);
    REQUIRE(atoms[1].size() == 1);
    CHECK(atoms[1][0].getId() == 10);
    CHECK(atoms[1][0].getType() == 2);
    CHECK(atoms[1][0].getX() == Catch::Approx(2.25));

    const pu::DumpFrameSoA soa0 = parser.readDumpFrameSoA(0);
    CHECK(soa0.timestep == 100);
    REQUIRE(soa0.ids.size() == 3);
    CHECK(soa0.ids[1] == 20);
    CHECK(soa0.types[1] == 2);
    CHECK(soa0.coords[3] == Catch::Approx(4.5));
    CHECK(soa0.nx[1] == 2);

    parser.read();
    CHECK(parser.hasKey("ATOMS"));
    CHECK(parser.getValuesForAt<long int>(0, "ATOMS", "id") ==
          std::vector<long int>{ 10, 20, 30 });
  }

  SECTION("Magic-header DUMPMAGIC binary dump (rev 1 and rev 2)")
  {
    TempFileGuard magicTmp("pylimer_test_magic_dump.bin");
    std::string payload;

    auto appendMagicHeader = [&](const int32_t revision,
                                 const int64_t timestep,
                                 const int64_t natoms,
                                 const std::string& cols) {
      writePod(payload, int64_t{ -9 });
      payload.append("DUMPMAGIC", 9);
      writePod(payload, int32_t{ 1 }); // endian
      writePod(payload, revision);
      writePod(payload, timestep);
      writePod(payload, natoms);
      writePod(payload, int32_t{ 0 }); // triclinic = 0
      for (int i = 0; i < 6; ++i) {
        writePod(payload, int32_t{ 0 });
      }
      writePod(payload, 0.0);
      writePod(payload, 10.0);
      writePod(payload, 0.0);
      writePod(payload, 20.0);
      writePod(payload, 0.0);
      writePod(payload, 30.0);
      writePod(payload, int32_t{ 6 }); // size_one
      if (revision >= 2) {
        const std::string unit = "lj";
        writePod(payload, static_cast<int32_t>(unit.size()));
        payload.append(unit);
        payload.push_back(char{ 1 }); // time_flag
        writePod(payload, 0.5);       // time
      }
      writePod(payload, static_cast<int32_t>(cols.size()));
      payload.append(cols);
    };

    // Frame 0: rev 1
    appendMagicHeader(1, 500, 1, "id type xsu ysu zsu vx");
    writePod(payload, int32_t{ 1 }); // nchunk
    writePod(payload, int32_t{ 6 });
    const double r1[6] = { 7.0, 3.0, 0.5, 0.25, 0.1, -1.25 };
    for (const double v : r1) {
      writePod(payload, v);
    }

    // Frame 1: rev 2
    appendMagicHeader(2, 600, 1, "id type xu yu zu KE");
    writePod(payload, int32_t{ 1 });
    writePod(payload, int32_t{ 6 });
    const double r2[6] = { 7.0, 3.0, 1.5, 2.5, 3.5, 42.5 };
    for (const double v : r2) {
      writePod(payload, v);
    }

    magicTmp.writeBinary(payload);

    pu::DumpFileParser parser(magicTmp.path.string());
    CHECK(parser.isBinaryFile());
    REQUIRE(parser.getLength() == 2);
    CHECK(parser.readTimeSteps() == std::vector<int64_t>{ 500, 600 });

    const pu::DumpFrameSoA f0 = parser.readDumpFrameSoA(
      0,
      pu::ReadableDumpFileSections::TIMESTEP |
        pu::ReadableDumpFileSections::BOX | pu::ReadableDumpFileSections::ATOM |
        pu::ReadableDumpFileSections::EXTRA_ATOM);
    REQUIRE(f0.ids.size() == 1);
    CHECK(f0.ids[0] == 7);
    CHECK(f0.types[0] == 3);
    CHECK(f0.coords[0] == Catch::Approx(5.0));
    CHECK(f0.coords[1] == Catch::Approx(5.0));
    CHECK(f0.coords[2] == Catch::Approx(3.0));
    CHECK(f0.nx[0] == 0);
    CHECK(f0.extraProps.at("vx") == std::vector<double>{ -1.25 });

    const pu::DumpFrameSoA f1 = parser.readDumpFrameSoA(
      1,
      pu::ReadableDumpFileSections::TIMESTEP |
        pu::ReadableDumpFileSections::BOX | pu::ReadableDumpFileSections::ATOM |
        pu::ReadableDumpFileSections::EXTRA_ATOM);
    CHECK(f1.timestep == 600);
    CHECK(f1.coords[0] == Catch::Approx(1.5));
    CHECK(f1.extraProps.at("KE") == std::vector<double>{ 42.5 });
  }

  SECTION(
    "Parallel large-section parsing and writing round-trip (>= 12k atoms)")
  {
    const size_t nAtoms = 12500;
    TempFileGuard largeDataTmp("pylimer_test_large_parallel.data");
    {
      std::string content;
      content.reserve(nAtoms * 120);
      content += "Large parallel test data\n\n";
      content += std::to_string(nAtoms) + " atoms\n";
      content += std::to_string(nAtoms - 1) + " bonds\n";
      content += "1 atom types\n1 bond types\n";
      content += "0.0 100.0 xlo xhi\n0.0 100.0 ylo yhi\n0.0 100.0 zlo zhi\n\n";
      content += "Masses\n\n1 1.0\n\nAtoms # full\n\n";
      for (size_t i = 1; i <= nAtoms; ++i) {
        content += std::to_string(i) + " 1 1 " + std::to_string(0.001 * i) +
                   " " + std::to_string(0.005 * i) + " 2.5 3.5 0 1 -1\n";
      }
      content += "\nBonds\n\n";
      for (size_t i = 1; i < nAtoms; ++i) {
        content += std::to_string(i) + " 1 " + std::to_string(i) + " " +
                   std::to_string(i + 1) + "\n";
      }
      content += "\nVelocities\n\n";
      for (size_t i = 1; i <= nAtoms; ++i) {
        content += std::to_string(i) + " 0.1 -0.2 0.3\n";
      }
      largeDataTmp.writeBinary(content);
    }

    pu::DataFileParser parser;
    parser.read(largeDataTmp.path.string(), pu::AtomStyle::FULL);
    REQUIRE(parser.getNrOfAtoms() == static_cast<int>(nAtoms));
    REQUIRE(parser.getNrOfBonds() == static_cast<int>(nAtoms - 1));
    CHECK(parser.getAtomIds()[0] == 1);
    CHECK(parser.getAtomIds()[nAtoms - 1] == static_cast<int64_t>(nAtoms));
    CHECK(parser.getAdditionalAtomData().at("charge")[nAtoms - 1] ==
          Catch::Approx(0.001 * nAtoms));
    CHECK(parser.getAdditionalAtomData().at("vx")[nAtoms - 1] ==
          Catch::Approx(0.1));

    // Write back with DataFileWriter (parallel formatting + flat reindex)
    pe::UniverseSequence seq;
    seq.setDataFileAtomStyle({ pu::AtomStyle::FULL });
    seq.initializeFromDataSequence({ largeDataTmp.path.string() });
    const pe::Universe u = seq.atIndex(0);

    TempFileGuard largeWriteTmp("pylimer_test_large_parallel_written.data");
    pu::DataFileWriter writer(u);
    writer.configAtomStyle(pu::AtomStyle::FULL);
    writer.configReindexAtoms(true);
    writer.configIncludeAngles(false);
    writer.configIncludeDihedralAngles(false);
    writer.writeToFile(largeWriteTmp.path.string());

    pu::DataFileParser parser2;
    parser2.read(largeWriteTmp.path.string(), pu::AtomStyle::FULL);
    CHECK(parser2.getNrOfAtoms() == static_cast<int>(nAtoms));
    CHECK(parser2.getNrOfBonds() == static_cast<int>(nAtoms - 1));
    CHECK(parser2.getAdditionalAtomData().at("vz")[0] == Catch::Approx(0.3));

    // Large dump frame SoA vs readAtoms equivalence (>= 12k atoms)
    TempFileGuard largeDumpTmp("pylimer_test_large_parallel_dump.lammpstrj");
    {
      std::string dBuf;
      dBuf.reserve(nAtoms * 48);
      dBuf += "ITEM: TIMESTEP\n42\nITEM: NUMBER OF ATOMS\n" +
              std::to_string(nAtoms) +
              "\nITEM: BOX BOUNDS pp pp pp\n0.0 100.0\n0.0 100.0\n0.0 100.0\n"
              "ITEM: ATOMS id type x y z ix iy iz\n";
      for (size_t i = 1; i <= nAtoms; ++i) {
        dBuf += std::to_string(i) + " 1 " + std::to_string(0.004 * i) +
                " 2.0 3.0 0 1 -1\n";
      }
      largeDumpTmp.writeBinary(dBuf);
    }

    pu::DumpFileParser dumpParser(largeDumpTmp.path.string());
    const std::vector<std::vector<pe::Atom>> aosAtoms = dumpParser.readAtoms();
    const pu::DumpFrameSoA soaFrame = dumpParser.readDumpFrameSoA(0);
    REQUIRE(aosAtoms.size() == 1);
    REQUIRE(aosAtoms[0].size() == nAtoms);
    REQUIRE(soaFrame.ids.size() == nAtoms);
    for (size_t i = 0; i < nAtoms; i += 499) {
      CHECK(soaFrame.ids[i] == aosAtoms[0][i].getId());
      CHECK(soaFrame.types[i] == aosAtoms[0][i].getType());
      CHECK(soaFrame.coords[static_cast<Eigen::Index>(i) * 3] ==
            Catch::Approx(aosAtoms[0][i].getX()));
      CHECK(soaFrame.ny[i] == aosAtoms[0][i].getNY());
    }
  }
}

#ifdef OPENMP_FOUND
TEST_CASE("parseLinesInParallelChunks copes with a smaller OpenMP team",
          "[utils][io]")
{
  constexpr size_t nLines = 1000;
  std::string text;
  for (size_t i = 0; i < nLines; ++i) {
    text += std::to_string(i) + "\n";
  }
  const char* const start = text.data();
  const char* const end = start + text.size();
  const auto nextLine =
    [](const char*& cursor, const char* const last, std::string_view& line) {
      return pu::nextLineView(cursor, last, line);
    };
  std::vector<size_t> rows(nLines, nLines);
  const auto parseRow =
    [&](const size_t idx, std::string_view line, std::string& /* err */) {
      return pu::parseNumericToken(line, rows[idx]);
    };

  // nested parallelism is inactive by default: the team has a single thread,
  // although 8 are requested
#pragma omp parallel num_threads(2)
  {
#pragma omp single
    pu::parseLinesInParallelChunks(start, end, 8, nextLine, parseRow);
  }
  for (size_t i = 0; i < nLines; ++i) {
    REQUIRE(rows[i] == i);
  }

  CHECK_THROWS_AS(pu::parseLinesInParallelChunks(
                    start,
                    end,
                    4,
                    nextLine,
                    [](const size_t, std::string_view, std::string& err) {
                      err = "bad row";
                      return false;
                    }),
                  std::runtime_error);
  CHECK_THROWS_AS(pu::parseLinesInParallelChunks(
                    start,
                    end,
                    4,
                    nextLine,
                    [](const size_t, std::string_view, std::string&) -> bool {
                      throw std::out_of_range("bad row");
                    }),
                  std::out_of_range);
}
#endif

namespace {
struct ScopedTempDir
{
  std::filesystem::path dir;
  explicit ScopedTempDir(const std::string& name)
    : dir(std::filesystem::temp_directory_path() / name)
  {
    std::filesystem::remove_all(this->dir);
    std::filesystem::create_directories(this->dir);
  }
  ~ScopedTempDir()
  {
    std::error_code ec;
    std::filesystem::remove_all(this->dir, ec);
  }
};

void
writeCompressedBytes(const std::string& path,
                     const std::string& content,
                     const pu::CompressionFormat fmt)
{
  pu::CompressedOutputStream out(path, fmt);
  out.write(content.data(), content.size());
  out.close();
}

std::string
readAllRawBytes(const std::string& path)
{
  std::ifstream in(path, std::ios::binary);
  return std::string((std::istreambuf_iterator<char>(in)),
                     std::istreambuf_iterator<char>());
}

std::string
buildBinaryDumpBytes(const bool withMagic, const long int timestep)
{
  std::string buf;
  auto appendPod = [&buf](const auto& val) {
    buf.append(reinterpret_cast<const char*>(&val), sizeof(val));
  };
  if (withMagic) {
    const int64_t magicLen = -9;
    appendPod(magicLen);
    buf.append("DUMPMAGIC", 9);
    const int32_t endian = 1;
    appendPod(endian);
    const int32_t revision = 2;
    appendPod(revision);
  }
  const int64_t ts = static_cast<int64_t>(timestep);
  appendPod(ts);
  const int64_t nAtoms = 3;
  appendPod(nAtoms);
  const int32_t triclinic = 0;
  appendPod(triclinic);
  for (int i = 0; i < 6; ++i) {
    const int32_t b = 0;
    appendPod(b);
  }
  const double xlo = 0.0, xhi = 10.0, ylo = -1.0, yhi = 11.0, zlo = 2.0,
               zhi = 14.0;
  appendPod(xlo);
  appendPod(xhi);
  appendPod(ylo);
  appendPod(yhi);
  appendPod(zlo);
  appendPod(zhi);
  const int32_t sizeOne = 8;
  appendPod(sizeOne);
  if (withMagic) {
    const std::string unitStyle = "lj";
    const int32_t unitLen = static_cast<int32_t>(unitStyle.size());
    appendPod(unitLen);
    buf.append(unitStyle);
    const char timeFlag = 1;
    appendPod(timeFlag);
    const double timeVal = 1.5;
    appendPod(timeVal);
    const std::string cols = "id type x y z ix iy iz";
    const int32_t colLen = static_cast<int32_t>(cols.size());
    appendPod(colLen);
    buf.append(cols);
  }
  const int32_t nChunk = 1;
  appendPod(nChunk);
  const int32_t nDoubles = 3 * 8;
  appendPod(nDoubles);
  const double rows[3][8] = { { 1.0, 1.0, 1.25, 2.5, 3.75, 1.0, 0.0, -1.0 },
                              { 2.0, 2.0, 4.5, 5.25, 6.0, 0.0, 2.0, 0.0 },
                              { 3.0, 1.0, 7.75, 8.0, 9.5, -1.0, 1.0, 2.0 } };
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 8; ++c) {
      appendPod(rows[r][c]);
    }
  }
  return buf;
}

void
runCompressedDataAndDumpTests(const std::string& ext,
                              const pu::CompressionFormat fmt)
{
  const ScopedTempDir tmp("pylimer_compressed_io_" + ext);

  // 1. Compressed DataFileWriter -> DataFileParser round-trip (triclinic,
  // masses, bonds, angles, dihedrals, velocities, extra property)
  pe::Box triBox(0.0, 10.0, 0.0, 12.0, 0.0, 14.0, 1.5, -0.5, 0.75);
  pe::Universe u(triBox);
  const std::unordered_map<std::string, std::vector<double>> extraAtomData = {
    { "vx", { 0.1, -0.2, 0.3, -0.4 } },
    { "vy", { 1.1, -1.2, 1.3, -1.4 } },
    { "vz", { 2.1, -2.2, 2.3, -2.4 } },
    { "charge", { -0.5, 0.5, 0.25, -0.25 } }
  };
  u.addAtoms({ 1, 2, 3, 4 },
             { 1, 1, 2, 1 },
             { 1.0, 2.5, 4.0, 6.2 },
             { 0.5, 1.5, 2.5, 3.5 },
             { 2.0, 3.0, 4.0, 5.0 },
             { 0, 1, 0, -1 },
             { 0, 0, 1, 0 },
             { 1, -1, 0, 0 },
             extraAtomData);
  u.setMasses({ { 1, 1.0 }, { 2, 2.5 } });
  u.addBonds({ 1, 2, 3 }, { 2, 3, 4 }, { 1, 2, 1 });
  u.addAngles({ 1, 2 }, { 2, 3 }, { 3, 4 }, { 1, 1 });
  u.addDihedralAngles({ 1 }, { 2 }, { 3 }, { 4 }, { 1 });

  const std::string plainDataPath = (tmp.dir / "sample.data").string();
  const std::string autoCompDataPath =
    (tmp.dir / ("sample.data." + ext)).string();
  const std::string explicitCompDataPath =
    (tmp.dir / "sample_explicit.dat").string();

  pu::DataFileWriter writer(u);
  writer.configAtomStyle(pu::AtomStyle::FULL);
  writer.configIncludeAngles(true);
  writer.configIncludeDihedralAngles(true);
  writer.configIncludeVelocities(true);
  writer.writeToFile(plainDataPath);
  writer.configCompression(pu::CompressionFormat::AUTO);
  writer.configCompressionLevel(3);
  writer.writeToFile(autoCompDataPath);
  writer.configCompression(fmt);
  writer.writeToFile(explicitCompDataPath);

  pu::DataFileParser plainParser;
  plainParser.read(plainDataPath, pu::AtomStyle::FULL);
  pu::DataFileParser autoParser;
  autoParser.read(autoCompDataPath, pu::AtomStyle::FULL);
  pu::DataFileParser explicitParser;
  explicitParser.read(explicitCompDataPath, pu::AtomStyle::FULL);

  for (const pu::DataFileParser* const cp : { &autoParser, &explicitParser }) {
    REQUIRE(cp->getNrOfAtoms() == plainParser.getNrOfAtoms());
    REQUIRE(cp->getNrOfBonds() == plainParser.getNrOfBonds());
    REQUIRE(cp->getNrOfAngles() == plainParser.getNrOfAngles());
    REQUIRE(cp->getNrOfDihedralAngles() == plainParser.getNrOfDihedralAngles());
    CHECK(cp->isTriclinic());
    CHECK(cp->getTiltXY() == Catch::Approx(plainParser.getTiltXY()));
    CHECK(cp->getTiltXZ() == Catch::Approx(plainParser.getTiltXZ()));
    CHECK(cp->getTiltYZ() == Catch::Approx(plainParser.getTiltYZ()));
    CHECK(cp->getMasses() == plainParser.getMasses());
    CHECK(cp->getAtomIds() == plainParser.getAtomIds());
    CHECK(cp->getAtomTypes() == plainParser.getAtomTypes());
    CHECK(cp->getAtomNx() == plainParser.getAtomNx());
    CHECK(cp->getAtomNy() == plainParser.getAtomNy());
    CHECK(cp->getAtomNz() == plainParser.getAtomNz());
    CHECK(cp->getBondFrom() == plainParser.getBondFrom());
    CHECK(cp->getBondTo() == plainParser.getBondTo());
    CHECK(cp->getAngleVia() == plainParser.getAngleVia());
    CHECK(cp->getDihedralAngleTo() == plainParser.getDihedralAngleTo());
    for (size_t i = 0; i < plainParser.getAtomX().size(); ++i) {
      CHECK(cp->getAtomX()[i] == Catch::Approx(plainParser.getAtomX()[i]));
      CHECK(cp->getAtomY()[i] == Catch::Approx(plainParser.getAtomY()[i]));
      CHECK(cp->getAtomZ()[i] == Catch::Approx(plainParser.getAtomZ()[i]));
      CHECK(cp->getAdditionalAtomData().at("charge")[i] ==
            Catch::Approx(plainParser.getAdditionalAtomData().at("charge")[i]));
      CHECK(cp->getAdditionalAtomData().at("vx")[i] ==
            Catch::Approx(plainParser.getAdditionalAtomData().at("vx")[i]));
      CHECK(cp->getAdditionalAtomData().at("vy")[i] ==
            Catch::Approx(plainParser.getAdditionalAtomData().at("vy")[i]));
      CHECK(cp->getAdditionalAtomData().at("vz")[i] ==
            Catch::Approx(plainParser.getAdditionalAtomData().at("vz")[i]));
    }
  }

  // 2. Large (> 12,000 atoms) data file exercising chunked parallel parsing
  constexpr size_t nLarge = 12500;
  pe::Universe largeU(100.0, 100.0, 100.0);
  std::vector<pe::AtomId> lIds(nLarge);
  std::vector<int> lTypes(nLarge, 1);
  std::vector<double> lx(nLarge), ly(nLarge), lz(nLarge);
  std::vector<int> lnx(nLarge, 0), lny(nLarge, 0), lnz(nLarge, 0);
  for (size_t i = 0; i < nLarge; ++i) {
    lIds[i] = static_cast<pe::AtomId>(i + 1);
    lx[i] = static_cast<double>(i % 100) * 0.5;
    ly[i] = static_cast<double>((i / 100) % 100) * 0.5;
    lz[i] = static_cast<double>(i / 10000) * 0.5;
  }
  largeU.addAtoms(lIds, lTypes, lx, ly, lz, lnx, lny, lnz);
  const std::string largeDataPath = (tmp.dir / ("large.data." + ext)).string();
  pu::DataFileWriter largeWriter(largeU);
  largeWriter.writeToFile(largeDataPath);
  pu::DataFileParser largeParser;
  largeParser.read(largeDataPath, pu::AtomStyle::ANGLE);
  REQUIRE(largeParser.getNrOfAtoms() == static_cast<int>(nLarge));
  CHECK(largeParser.getAtomIds().front() == 1);
  CHECK(largeParser.getAtomIds().back() == static_cast<int64_t>(nLarge));
  CHECK(largeParser.getAtomX()[12345] == Catch::Approx(lx[12345]));

  // 3. Multi-frame ASCII dump (including random access, copy ctor, readNGroups,
  // and > 12,000-atom frame)
  std::string asciiDump;
  for (int f = 0; f < 3; ++f) {
    asciiDump += "ITEM: TIMESTEP\n" + std::to_string(f * 100) + "\n";
    asciiDump += "ITEM: NUMBER OF ATOMS\n4\n";
    asciiDump += "ITEM: BOX BOUNDS pp pp pp\n";
    asciiDump += "0.0 10.0\n0.0 12.0\n0.0 14.0\n";
    asciiDump += "ITEM: ATOMS id type x y z ix iy iz\n";
    for (int a = 1; a <= 4; ++a) {
      asciiDump += std::to_string(a) + " " + std::to_string((a % 2) + 1) + " " +
                   std::to_string(static_cast<double>(a) + 0.1 * f) + " " +
                   std::to_string(static_cast<double>(a) * 0.5) + " 1.0 " +
                   std::to_string(f) + " 0 0\n";
    }
  }
  const std::string compDumpPath =
    (tmp.dir / ("traj.lammpstrj." + ext)).string();
  writeCompressedBytes(compDumpPath, asciiDump, fmt);

  pu::DumpFileParser dumpParser(compDumpPath);
  CHECK(dumpParser.isCompressedFile());
  CHECK_FALSE(dumpParser.isBinaryFile());
  REQUIRE(dumpParser.getLength() == 3);
  CHECK(dumpParser.readTimeSteps() == std::vector<int64_t>{ 0, 100, 200 });
  const std::vector<pe::Box> boxes = dumpParser.readBoxes();
  REQUIRE(boxes.size() == 3);
  CHECK(boxes[0].getLx() == Catch::Approx(10.0));
  const std::vector<std::vector<pe::Atom>> atoms = dumpParser.readAtoms();
  REQUIRE(atoms.size() == 3);
  REQUIRE(atoms[2].size() == 4);
  CHECK(atoms[2][0].getX() == Catch::Approx(1.2));
  CHECK(atoms[2][0].getNX() == 2);

  // Backward random access via readDumpFrameSoA
  const pu::DumpFrameSoA f2 = dumpParser.readDumpFrameSoA(2);
  const pu::DumpFrameSoA f0 = dumpParser.readDumpFrameSoA(0);
  CHECK(f2.timestep == 200);
  CHECK(f0.timestep == 0);
  CHECK(f0.coords[0] == Catch::Approx(1.0));
  CHECK(f2.coords[0] == Catch::Approx(1.2));

  // Copy constructor independence
  pu::DumpFileParser dumpCopy = dumpParser;
  CHECK(dumpCopy.isCompressedFile());
  CHECK(dumpCopy.readDumpFrameSoA(1).timestep == 100);
  CHECK(dumpParser.readDumpFrameSoA(2).timestep == 200);

  // readNGroups + getValuesForAt
  dumpParser.readNGroups(1, 2);
  CHECK(dumpParser.getValuesForAt<long int>(1, "TIMESTEP", 0) ==
        std::vector<long int>{ 100 });
  CHECK(dumpParser.getValuesForAt<double>(2, "ATOMS", "x")[0] ==
        Catch::Approx(1.2));

  // Large ASCII dump frame (> 12,000 atoms)
  std::string largeDump = "ITEM: TIMESTEP\n42\nITEM: NUMBER OF ATOMS\n" +
                          std::to_string(nLarge) +
                          "\nITEM: BOX BOUNDS pp pp pp\n0 50\n0 50\n0 50\n"
                          "ITEM: ATOMS id type x y z ix iy iz\n";
  for (size_t i = 0; i < nLarge; ++i) {
    largeDump += std::to_string(i + 1) + " 1 " +
                 std::to_string(static_cast<double>(i) * 0.001) +
                 " 2.0 3.0 0 1 0\n";
  }
  const std::string largeDumpPath =
    (tmp.dir / ("large.lammpstrj." + ext)).string();
  writeCompressedBytes(largeDumpPath, largeDump, fmt);
  pu::DumpFileParser largeDumpParser(largeDumpPath);
  REQUIRE(largeDumpParser.getLength() == 1);
  const pu::DumpFrameSoA largeFrame = largeDumpParser.readDumpFrameSoA(0);
  REQUIRE(largeFrame.ids.size() == nLarge);
  CHECK(largeFrame.ids[12345] == 12346);
  CHECK(largeFrame.coords[12345 * 3] == Catch::Approx(12.345));
  CHECK(largeFrame.ny[12345] == 1);

  // 4. Multi-member / multi-frame concatenated stream
  const std::string partAPath = (tmp.dir / ("partA." + ext)).string();
  const std::string partBPath = (tmp.dir / ("partB." + ext)).string();
  writeCompressedBytes(partAPath,
                       "ITEM: TIMESTEP\n10\nITEM: NUMBER OF ATOMS\n1\n"
                       "ITEM: BOX BOUNDS pp pp pp\n0 5\n0 5\n0 5\n"
                       "ITEM: ATOMS id type x y z\n1 1 1.0 2.0 3.0\n",
                       fmt);
  writeCompressedBytes(partBPath,
                       "ITEM: TIMESTEP\n20\nITEM: NUMBER OF ATOMS\n1\n"
                       "ITEM: BOX BOUNDS pp pp pp\n0 5\n0 5\n0 5\n"
                       "ITEM: ATOMS id type x y z\n1 1 4.0 5.0 6.0\n",
                       fmt);
  const std::string multiPath = (tmp.dir / ("multi.lammpstrj." + ext)).string();
  {
    std::ofstream out(multiPath, std::ios::binary | std::ios::trunc);
    out << readAllRawBytes(partAPath) << readAllRawBytes(partBPath);
  }
  pu::DumpFileParser multiParser(multiPath);
  REQUIRE(multiParser.getLength() == 2);
  CHECK(multiParser.readTimeSteps() == std::vector<int64_t>{ 10, 20 });
  const std::vector<std::vector<pe::Atom>> multiAtoms = multiParser.readAtoms();
  CHECK(multiAtoms[0][0].getX() == Catch::Approx(1.0));
  CHECK(multiAtoms[1][0].getX() == Catch::Approx(4.0));

  // 5. Binary compressed dumps (magic header + classic binary)
  for (const bool withMagic : { true, false }) {
    const std::string binBytes =
      buildBinaryDumpBytes(withMagic, 50) + buildBinaryDumpBytes(withMagic, 60);
    const std::string binPath =
      (tmp.dir / ((withMagic ? "magic.bin." : "classic.bin.") + ext)).string();
    writeCompressedBytes(binPath, binBytes, fmt);

    pu::DumpFileParser binParser(binPath);
    CHECK(binParser.isCompressedFile());
    CHECK(binParser.isBinaryFile());
    REQUIRE(binParser.getLength() == 2);
    CHECK(binParser.readTimeSteps() == std::vector<int64_t>{ 50, 60 });
    const pu::DumpFrameSoA bFrame1 = binParser.readDumpFrameSoA(1);
    REQUIRE(bFrame1.ids.size() == 3);
    CHECK(bFrame1.coords[0] == Catch::Approx(1.25));
    CHECK(bFrame1.ny[1] == 2);
    CHECK(bFrame1.box.getLz() == Catch::Approx(12.0));
    binParser.readNGroups(0, 1);
    CHECK(binParser.getValuesForAt<long int>(0, "TIMESTEP", 0) ==
          std::vector<long int>{ 50 });
  }

  // 6. Error handling: truncated & corrupt compressed files
  const std::string goodRaw = readAllRawBytes(compDumpPath);
  REQUIRE(goodRaw.size() > 6);
  const std::string truncPath = (tmp.dir / ("truncated." + ext)).string();
  {
    std::ofstream out(truncPath, std::ios::binary | std::ios::trunc);
    out.write(goodRaw.data(), static_cast<std::streamsize>(goodRaw.size() - 4));
  }
  CHECK_THROWS_AS(pu::DumpFileParser(truncPath), std::runtime_error);

  const std::string corruptPath = (tmp.dir / ("corrupt." + ext)).string();
  {
    std::ofstream out(corruptPath, std::ios::binary | std::ios::trunc);
    out << "definitely not valid compressed bytes";
  }
  CHECK_THROWS_AS(pu::DumpFileParser(corruptPath), std::runtime_error);
}
} // namespace

TEST_CASE("Dump frames without a number of atoms are read completely",
          "[io][DumpFileParser][CompressedStream]")
{
  const bool compressed = GENERATE(false, true);
  CAPTURE(compressed);
#ifndef PYLIMER_HAS_ZLIB
  if (compressed) {
    SKIP("Built without zlib support.");
  }
#endif

  // around the growth steps of the buffers; the last one is a large frame
  const std::vector<size_t> nAtomsPerFrame = { 1, 0, 1023, 1024, 1025, 20000 };
  std::string dump;
  for (size_t frame = 0; frame < nAtomsPerFrame.size(); ++frame) {
    dump += "ITEM: TIMESTEP\n" + std::to_string(frame) +
            "\nITEM: BOX BOUNDS pp pp pp\n0 50\n0 50\n0 50\n"
            "ITEM: ATOMS id type x y z ix vx\n";
    for (size_t i = 0; i < nAtomsPerFrame[frame]; ++i) {
      const std::string id = std::to_string(i + 1);
      dump += id + " 2 " + id + ".5 2.0 3.0 -1 " + id + ".25\n";
      if (i == 500) {
        dump += "\n"; // blank lines are skipped
      }
    }
  }

  const ScopedTempDir tmp(std::string("pylimer_uncounted_dump_") +
                          (compressed ? "gz" : "plain"));
  const std::string path =
    (tmp.dir / (compressed ? "dump.lammpstrj.gz" : "dump.lammpstrj")).string();
  if (compressed) {
    writeCompressedBytes(path, dump, pu::CompressionFormat::GZIP);
  } else {
    std::ofstream(path, std::ios::binary) << dump;
  }

  pu::DumpFileParser parser(path);
  REQUIRE(parser.getLength() == nAtomsPerFrame.size());
  for (size_t frame = 0; frame < nAtomsPerFrame.size(); ++frame) {
    CAPTURE(frame);
    const size_t nAtoms = nAtomsPerFrame[frame];
    const pu::DumpFrameSoA soa =
      parser.readDumpFrameSoA(frame,
                              pu::ReadableDumpFileSections::TIMESTEP |
                                pu::ReadableDumpFileSections::ATOM |
                                pu::ReadableDumpFileSections::EXTRA_ATOM);
    CHECK(soa.timestep == static_cast<int64_t>(frame));
    REQUIRE(soa.ids.size() == nAtoms);
    REQUIRE(soa.types.size() == nAtoms);
    REQUIRE(soa.coords.size() == static_cast<Eigen::Index>(3 * nAtoms));
    CHECK(soa.nx == std::vector<int32_t>(nAtoms, -1));
    CHECK(soa.ny == std::vector<int32_t>(nAtoms, 0));
    CHECK(soa.nz == std::vector<int32_t>(nAtoms, 0));
    const std::vector<double>& vx = soa.extraProps.at("vx");
    REQUIRE(vx.size() == nAtoms);
    size_t nWrong = 0;
    for (size_t i = 0; i < nAtoms; ++i) {
      const double id = static_cast<double>(i + 1);
      const Eigen::Vector3d expected(id + 0.5, 2.0, 3.0);
      const bool ok =
        soa.ids[i] == static_cast<pe::AtomId>(i + 1) && soa.types[i] == 2 &&
        soa.coords.segment<3>(3 * static_cast<Eigen::Index>(i)) == expected &&
        vx[i] == id + 0.25;
      nWrong += ok ? 0 : 1;
    }
    CHECK(nWrong == 0);
  }
}

TEST_CASE("The number of atom types covers both atoms and masses",
          "[io][DataFileWriter]")
{
  const ScopedTempDir tmp("pylimer_nr_of_atom_types");
  const std::string path = (tmp.dir / "types.data").string();
  const auto writtenNrOfAtomTypes = [&](pe::Universe& universe) -> int {
    pu::DataFileWriter writer(universe);
    writer.writeToFile(path);
    std::ifstream file(path);
    std::string line;
    while (std::getline(file, line)) {
      const size_t pos = line.find(" atom types");
      if (pos != std::string::npos) {
        return std::stoi(line.substr(0, pos));
      }
    }
    return -1;
  };

  pe::Universe universe(10., 10., 10.);
  CHECK(writtenNrOfAtomTypes(universe) == 0);
  universe.setMasses({ { 1, 1. }, { 2, 1. } });
  CHECK(writtenNrOfAtomTypes(universe) == 2);
  universe.addAtoms({ 1, 2 },
                    { 3, 1 },
                    { 1., 2. },
                    { 1., 2. },
                    { 1., 2. },
                    { 0, 0 },
                    { 0, 0 },
                    { 0, 0 });
  CHECK(writtenNrOfAtomTypes(universe) == 3);
  universe.setMasses({ { 1, 1. }, { 5, 1. } });
  CHECK(writtenNrOfAtomTypes(universe) == 5);
}

#ifdef PYLIMER_HAS_ZLIB
TEST_CASE("Compressed gzip (.gz) data and dump I/O works",
          "[utils][io][compression][gzip]")
{
  runCompressedDataAndDumpTests("gz", pu::CompressionFormat::GZIP);
}

TEST_CASE("Zero padding after a gzip member is ignored",
          "[utils][io][compression][gzip]")
{
  const ScopedTempDir tmp("pylimer_gzip_padding");
  const std::string path = (tmp.dir / "padded.gz").string();
  const std::string content = "some content\n";
  writeCompressedBytes(path, content, pu::CompressionFormat::GZIP);
  {
    std::ofstream out(path, std::ios::binary | std::ios::app);
    out << std::string(300 * 1024, '\0');
  }
  pu::CompressedInputStream in(path, pu::CompressionFormat::AUTO);
  std::string result(64, '\0');
  // twice, to cover rewinding
  for (int i = 0; i < 2; ++i) {
    const size_t nRead = in.read(result.data(), result.size());
    CHECK(result.substr(0, nRead) == content);
    CHECK(in.read(result.data(), result.size()) == 0);
    in.rewind();
  }
}
#endif

#ifdef PYLIMER_HAS_ZSTD
TEST_CASE("Compressed zstd (.zst) data and dump I/O works",
          "[utils][io][compression][zstd]")
{
  runCompressedDataAndDumpTests("zst", pu::CompressionFormat::ZSTD);
}
#endif

TEST_CASE("Small-chunk compressed reads drain buffered output at EOF",
          "[utils][io][compression]")
{
  std::string payload;
  payload.reserve(64 * 1024);
  for (int i = 0; i < 1024; ++i) {
    payload +=
      "line " + std::to_string(i) + " abcdefghijklmnopqrstuvwxyz0123456789\n";
  }

  auto checkSmallChunkReads = [&](const std::string& ext,
                                  const pu::CompressionFormat fmt) {
    const ScopedTempDir tmp("pylimer_small_chunk_" + ext);
    const std::string path = (tmp.dir / ("small_chunk." + ext)).string();
    writeCompressedBytes(path, payload, fmt);

    pu::CompressedInputStream in(path, fmt);
    std::string out;
    out.reserve(payload.size());
    char buf[512];
    while (true) {
      const size_t n = in.read(buf, sizeof(buf));
      if (n == 0) {
        break;
      }
      out.append(buf, n);
    }
    CHECK(out == payload);
  };

#ifdef PYLIMER_HAS_ZLIB
  checkSmallChunkReads("gz", pu::CompressionFormat::GZIP);
#endif
#ifdef PYLIMER_HAS_ZSTD
  checkSmallChunkReads("zst", pu::CompressionFormat::ZSTD);
#endif
#if !defined(PYLIMER_HAS_ZLIB) && !defined(PYLIMER_HAS_ZSTD)
  SKIP("Built without zlib or zstd support.");
#endif
}

TEST_CASE("DataFileParser handles tab and multi-space headers and rejects "
          "negative counts",
          "[utils][DataFileParser]")
{
  const ScopedTempDir tmp("pylimer_data_header_ws");

  const std::string wsPath = (tmp.dir / "whitespace.data").string();
  {
    std::ofstream out(wsPath, std::ios::binary | std::ios::trunc);
    out << "Header with tabs and extra spaces\n\n"
        << "2\t\tatoms\n"
        << "1   bonds\n"
        << "1\tatom\ttypes\n"
        << "1\t\tbond   types\n"
        << "0.0\t\t10.0   xlo\txhi\n"
        << "-1.0   9.0\tylo\t\tyhi\n"
        << "2.0\t12.0\tzlo   zhi\n"
        << "1.5\t-0.5   0.25\txy\t\txz\tyz\n\n"
        << "Masses\n\n"
        << "1 1.0\n\n"
        << "Atoms # atomic\n\n"
        << "1 1 1.0 2.0 3.0\n"
        << "2 1 4.0 5.0 6.0\n\n"
        << "Bonds\n\n"
        << "1 1 1 2\n";
  }

  pu::DataFileParser parser;
  parser.read(wsPath);
  CHECK(parser.getNrOfAtoms() == 2);
  CHECK(parser.getNrOfBonds() == 1);
  CHECK(parser.getNrOfAtomTypes() == 1);
  CHECK(parser.getNrOfBondTypes() == 1);
  CHECK(parser.getLowX() == Catch::Approx(0.0));
  CHECK(parser.getHighX() == Catch::Approx(10.0));
  CHECK(parser.getLowY() == Catch::Approx(-1.0));
  CHECK(parser.getHighY() == Catch::Approx(9.0));
  CHECK(parser.getLowZ() == Catch::Approx(2.0));
  CHECK(parser.getHighZ() == Catch::Approx(12.0));
  CHECK(parser.isTriclinic());
  CHECK(parser.getTiltXY() == Catch::Approx(1.5));
  CHECK(parser.getTiltXZ() == Catch::Approx(-0.5));
  CHECK(parser.getTiltYZ() == Catch::Approx(0.25));

  for (const std::string& badLine : {
         std::string("-1 atoms\n"),
         std::string("-2 bonds\n"),
         std::string("-3 atom types\n"),
       }) {
    const std::string badPath = (tmp.dir / "negative.data").string();
    std::ofstream out(badPath, std::ios::binary | std::ios::trunc);
    out << "Negative count test\n\n"
        << badLine << "0.0 10.0 xlo xhi\n0.0 10.0 ylo yhi\n0.0 10.0 zlo zhi\n";
    out.close();
    pu::DataFileParser badParser;
    CHECK_THROWS_AS(badParser.read(badPath), std::invalid_argument);
  }

  // must not be skipped silently, as the atoms would be missing
  const std::string malformedPath = (tmp.dir / "malformed.data").string();
  {
    std::ofstream out(malformedPath, std::ios::binary | std::ios::trunc);
    out << "Malformed count\n\n2 atoms unexpected\n"
        << "0.0 10.0 xlo xhi\n0.0 10.0 ylo yhi\n0.0 10.0 zlo zhi\n";
  }
  pu::DataFileParser malformedParser;
  CHECK_THROWS_AS(malformedParser.read(malformedPath), std::runtime_error);
}

TEST_CASE("Binary and text triclinic dumps have BOX BOUNDS parity",
          "[utils][DumpFileParser]")
{
  const ScopedTempDir tmp("pylimer_tri_box_bounds_parity");

  const double xLo = 1.0;
  const double xHi = 11.0;
  const double yLo = -2.0;
  const double yHi = 8.0;
  const double zLo = 0.5;
  const double zHi = 10.5;
  const double xy = 1.5;
  const double xz = -0.75;
  const double yz = 0.5;

  const double xLoBound = xLo + std::min({ 0.0, xy, xz, xy + xz });
  const double xHiBound = xHi + std::max({ 0.0, xy, xz, xy + xz });
  const double yLoBound = yLo + std::min(0.0, yz);
  const double yHiBound = yHi + std::max(0.0, yz);

  const std::string textPath = (tmp.dir / "tri.lammpstrj").string();
  {
    std::ofstream out(textPath, std::ios::binary | std::ios::trunc);
    out << std::setprecision(17) << "ITEM: TIMESTEP\n42\n"
        << "ITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS xy xz yz pp pp pp\n"
        << xLoBound << " " << xHiBound << " " << xy << "\n"
        << yLoBound << " " << yHiBound << " " << xz << "\n"
        << zLo << " " << zHi << " " << yz << "\n"
        << "ITEM: ATOMS id type x y z\n"
        << "1 1 2.0 3.0 4.0\n";
  }

  const std::string binPath = (tmp.dir / "tri.bin").string();
  {
    std::string buf;
    const auto appendPod = [&buf](const auto& val) {
      buf.append(reinterpret_cast<const char*>(&val), sizeof(val));
    };
    appendPod(int64_t{ -9 });
    buf.append("DUMPMAGIC", 9);
    appendPod(int32_t{ 1 }); // little endian
    appendPod(int32_t{ 2 }); // revision
    appendPod(int64_t{ 42 });
    appendPod(int64_t{ 1 }); // natoms
    appendPod(int32_t{ 1 }); // triclinic
    for (int i = 0; i < 6; ++i) {
      appendPod(int32_t{ 0 });
    }
    appendPod(xLoBound);
    appendPod(xHiBound);
    appendPod(yLoBound);
    appendPod(yHiBound);
    appendPod(zLo);
    appendPod(zHi);
    appendPod(xy);
    appendPod(xz);
    appendPod(yz);
    appendPod(int32_t{ 5 });  // size_one
    appendPod(int32_t{ 0 });  // unit_style_len
    buf.push_back(char{ 0 }); // time_flag
    const std::string cols = "id type x y z";
    appendPod(static_cast<int32_t>(cols.size()));
    buf.append(cols);
    appendPod(int32_t{ 1 }); // nchunk
    appendPod(int32_t{ 5 }); // nDoubles
    const double atomRow[5] = { 1.0, 1.0, 2.0, 3.0, 4.0 };
    for (const double v : atomRow) {
      appendPod(v);
    }
    std::ofstream out(binPath, std::ios::binary | std::ios::trunc);
    out.write(buf.data(), static_cast<std::streamsize>(buf.size()));
  }

  pu::DumpFileParser textParser(textPath);
  pu::DumpFileParser binParser(binPath);
  textParser.read();
  binParser.read();

  CHECK(textParser.keyHasColumn("BOX BOUNDS", "xy"));
  CHECK(textParser.keyHasColumn("BOX BOUNDS", "xz"));
  CHECK(textParser.keyHasColumn("BOX BOUNDS", "yz"));
  CHECK(binParser.keyHasColumn("BOX BOUNDS", "xy"));
  CHECK(binParser.keyHasColumn("BOX BOUNDS", "xz"));
  CHECK(binParser.keyHasColumn("BOX BOUNDS", "yz"));

  for (size_t col = 0; col < 3; ++col) {
    const std::vector<double> textVals =
      textParser.getValuesForAt<double>(0, "BOX BOUNDS", col);
    const std::vector<double> binVals =
      binParser.getValuesForAt<double>(0, "BOX BOUNDS", col);
    REQUIRE(textVals.size() == 3);
    REQUIRE(binVals.size() == 3);
    for (size_t row = 0; row < 3; ++row) {
      CHECK(binVals[row] == Catch::Approx(textVals[row]).margin(1e-12));
    }
  }
}

TEST_CASE("MappedFileView rejects directories", "[utils][io][MappedFileView]")
{
  const ScopedTempDir tmp("pylimer_mapped_dir_reject");
  CHECK_THROWS_AS(pu::MappedFileView(tmp.dir.string()), std::runtime_error);
}

TEST_CASE("The endianness of classic binary dumps is inferred",
          "[utils][io][DumpFileParser]")
{
  const ScopedTempDir tmp("pylimer_binary_endianness");
  const std::string path = (tmp.dir / "dump.bin").string();

  struct ClassicFrame
  {
    int64_t timestep;
    int32_t nAtoms;
    int32_t triclinic;
  };
  const bool swapped = GENERATE(false, true);
  const std::string magic = GENERATE("", "DUMPCUSTOM");
  // 65536 and 2^40 atoms (or steps) are each other's byte-swapped version;
  // the swapped time step 128 is the smallest 64-bit integer
  const ClassicFrame frame = GENERATE(ClassicFrame{ 0, 0, 0 },
                                      ClassicFrame{ 0, 1, 0 },
                                      ClassicFrame{ 0, 2, 1 },
                                      ClassicFrame{ 128, 1, 0 },
                                      ClassicFrame{ 65536, 0, 0 },
                                      ClassicFrame{ 0, 65536, 0 },
                                      ClassicFrame{ 65536, 65536, 1 });
  CAPTURE(swapped, magic, frame.timestep, frame.nAtoms, frame.triclinic);

  std::string payload;
  const auto append = [&payload, swapped](const auto value) {
    std::string bytes(reinterpret_cast<const char*>(&value), sizeof(value));
    if (swapped) {
      std::reverse(bytes.begin(), bytes.end());
    }
    payload += bytes;
  };
  if (!magic.empty()) {
    append(-static_cast<int64_t>(magic.size()));
    payload += magic;
    append(int32_t{ 1 }); // endianness
    append(int32_t{ 1 }); // revision
  }
  append(frame.timestep);
  append(static_cast<int64_t>(frame.nAtoms));
  append(frame.triclinic);
  for (int i = 0; i < 6; ++i) {
    append(int32_t{ 0 });
  }
  for (const double bound : { 0., 10., 0., 20., 0., 30. }) {
    append(bound);
  }
  if (frame.triclinic != 0) {
    for (int i = 0; i < 3; ++i) {
      append(0.);
    }
  }
  append(int32_t{ 3 }); // size_one
  if (!magic.empty()) {
    const std::string columns = "x y z";
    append(static_cast<int32_t>(columns.size()));
    payload += columns;
  }
  append(int32_t{ 1 }); // nchunk
  append(3 * frame.nAtoms);
  for (int i = 0; i < frame.nAtoms; ++i) {
    for (const double coordinate : { 1.5, 2.5, 3.5 }) {
      append(coordinate);
    }
  }
  {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    out << payload;
  }

  pu::DumpFileParser parser(path);
  REQUIRE(parser.getNrOfFrames() == 1);
  const pu::DumpFrameSoA soa = parser.readDumpFrameSoA(0);
  CHECK(soa.timestep == frame.timestep);
  CHECK(soa.box.getLz() == Catch::Approx(30.));
  REQUIRE(soa.ids.size() == static_cast<size_t>(frame.nAtoms));
  if (frame.nAtoms > 0) {
    CHECK(soa.coords[soa.coords.size() - 1] == 3.5);
  }
}

TEST_CASE("Concatenated and truncated compressed streams are handled",
          "[utils][io][compression]")
{
  const ScopedTempDir tmp("pylimer_concatenated_streams");
  std::vector<pu::CompressionFormat> formats;
#ifdef PYLIMER_HAS_ZLIB
  formats.push_back(pu::CompressionFormat::GZIP);
#endif
#ifdef PYLIMER_HAS_ZSTD
  formats.push_back(pu::CompressionFormat::ZSTD);
#endif

  const auto readAll = [](const std::string& path,
                          const pu::CompressionFormat format,
                          const size_t chunkSize) -> std::string {
    pu::CompressedInputStream in(path, format);
    std::string result;
    std::string chunk(chunkSize, '\0');
    while (const size_t nRead = in.read(chunk.data(), chunk.size())) {
      result.append(chunk, 0, nRead);
    }
    return result;
  };
  const std::string first(3000, 'a');
  const std::string second = "second\n";

  for (const pu::CompressionFormat format : formats) {
    const std::string path = (tmp.dir / "stream").string();
    std::string bytes;
    size_t firstSize = 0;
    for (const std::string& part : { first, std::string(), second }) {
      writeCompressedBytes(path, part, format);
      bytes += readAllRawBytes(path);
      if (firstSize == 0) {
        firstSize = bytes.size();
      }
    }
    const auto writeRaw = [&path, &bytes](const size_t nBytes) {
      std::ofstream out(path, std::ios::binary | std::ios::trunc);
      out.write(bytes.data(), static_cast<std::streamsize>(nBytes));
    };

    for (const size_t chunkSize :
         std::vector<size_t>{ 1, 7, 512, 3000, 3007, 100000 }) {
      CAPTURE(static_cast<int>(format), chunkSize);
      writeRaw(bytes.size());
      CHECK(readAll(path, format, chunkSize) == first + second);
      writeRaw(firstSize);
      CHECK(readAll(path, format, chunkSize) == first);
      for (const size_t nBytes :
           { size_t{ 5 }, firstSize - 1, firstSize + 3, bytes.size() - 1 }) {
        CAPTURE(nBytes);
        writeRaw(nBytes);
        CHECK_THROWS_AS(readAll(path, format, chunkSize), std::runtime_error);
      }
    }

    writeCompressedBytes(path, first, format);
    pu::CompressedOStream out(path, format);
    out << second;
    out.close();
    out << first << std::flush;
    CHECK(out.fail());
    CHECK(readAll(path, format, 512) == second);
  }
}

TEST_CASE("Dump frames are read identically from all kinds of sources",
          "[utils][io][DumpFileParser]")
{
  const ScopedTempDir tmp("pylimer_dump_source_parity");
  constexpr int nAtoms = 12000; // enough to be parsed in parallel

  std::ostringstream text;
  for (int frame = 0; frame < 2; ++frame) {
    text << "ITEM: TIMESTEP\n"
         << 5000000000 + frame << "\nITEM: NUMBER OF ATOMS\n"
         << nAtoms << "\nITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
         << "ITEM: ATOMS id type xs ys zs ix iy iz c_pe\n";
    for (int i = 0; i < nAtoms; ++i) {
      text << i + 1 << " " << 1 + i % 3 << " 0.25 0.5 0.75 " << i % 2
           << " 0 -1 " << i * (frame + 1) << "\n";
    }
  }
  const std::string content = text.str();

  std::vector<std::pair<std::string, pu::CompressionFormat>> sources = {
    { "dump.lammpstrj", pu::CompressionFormat::NONE }
  };
#ifdef PYLIMER_HAS_ZLIB
  sources.emplace_back("dump.lammpstrj.gz", pu::CompressionFormat::GZIP);
#endif
#ifdef PYLIMER_HAS_ZSTD
  sources.emplace_back("dump.lammpstrj.zst", pu::CompressionFormat::ZSTD);
#endif

#ifdef OPENMP_FOUND
  const int initialThreads = omp_get_max_threads();
  const std::vector<int> threadCounts = { 1, 4 };
#else
  const std::vector<int> threadCounts = { 1 };
#endif
  const pu::ReadableDumpFileSections sections =
    pu::ReadableDumpFileSections::TIMESTEP | pu::ReadableDumpFileSections::BOX |
    pu::ReadableDumpFileSections::ATOM |
    pu::ReadableDumpFileSections::EXTRA_ATOM_ONLY;

  for (const auto& [name, format] : sources) {
    const std::string path = (tmp.dir / name).string();
    for (const int nThreads : threadCounts) {
      CAPTURE(name, nThreads);
#ifdef OPENMP_FOUND
      omp_set_num_threads(nThreads);
#endif
      writeCompressedBytes(path, content, format);
      {
        pu::DumpFileParser parser(path);
        REQUIRE(parser.getNrOfFrames() == 2);
        // also out of order, to cover rewinding
        for (const int frame : { 1, 0 }) {
          const pu::DumpFrameSoA soa =
            parser.readDumpFrameSoA(static_cast<size_t>(frame), sections);
          CHECK(soa.timestep == 5000000000 + frame);
          REQUIRE(soa.ids.size() == static_cast<size_t>(nAtoms));
          REQUIRE(soa.extraProps.size() == 1);
          const std::vector<double>& energies = soa.extraProps.at("c_pe");
          REQUIRE(energies.size() == static_cast<size_t>(nAtoms));
          bool allEqual = true;
          for (int i = 0; i < nAtoms; ++i) {
            const size_t row = static_cast<size_t>(i);
            allEqual = allEqual && soa.ids[row] == i + 1 &&
                       soa.types[row] == 1 + i % 3 && soa.nx[row] == i % 2 &&
                       soa.nz[row] == -1 && soa.coords[3 * i + 2] == 7.5 &&
                       energies[row] == i * (frame + 1);
          }
          CHECK(allEqual);
        }
      }

      // drop the last rows
      writeCompressedBytes(
        path, content.substr(0, content.rfind("\n11990 ") + 1), format);
      pu::DumpFileParser truncated(path);
      REQUIRE(truncated.getNrOfFrames() == 2);
      CHECK(truncated.readDumpFrameSoA(0, sections).ids.size() ==
            static_cast<size_t>(nAtoms));
      CHECK_THROWS_WITH(truncated.readDumpFrameSoA(1, sections),
                        Catch::Matchers::StartsWith(
                          "File ended before all atoms could be read"));
    }
  }
#ifdef OPENMP_FOUND
  omp_set_num_threads(initialThreads);
#endif
}

TEST_CASE("Data files do not depend on the global locale",
          "[utils][io][DataFileWriter]")
{
  struct CommaPunctuation : std::numpunct<char>
  {
    char do_decimal_point() const override { return ','; }
    char do_thousands_sep() const override { return '.'; }
    std::string do_grouping() const override { return "\3"; }
  };

  const ScopedTempDir tmp("pylimer_writer_locale");
  const std::string path = (tmp.dir / "locale.data").string();
  pe::Universe universe(1234.5, 1234.5, 1234.5);
  universe.addAtoms(
    { 1 }, { 1 }, { 1.5 }, { 1.5 }, { 1.5 }, { 0 }, { 0 }, { 0 });
  universe.setMasses({ { 1, 1234.5 } });

  const std::locale previous = std::locale::global(
    std::locale(std::locale::classic(), new CommaPunctuation()));
  try {
    pu::DataFileWriter writer(universe);
    writer.writeToFile(path);
  } catch (...) {
    std::locale::global(previous);
    throw;
  }
  std::locale::global(previous);

  pu::DataFileParser parser;
  parser.read(path);
  CHECK(parser.getHighX() - parser.getLowX() == Catch::Approx(1234.5));
  CHECK(parser.getMasses().at(1) == Catch::Approx(1234.5));
}

#if defined(__unix__) || defined(__APPLE__)
TEST_CASE("Failed writes of data files are reported",
          "[utils][io][DataFileWriter]")
{
  const ScopedTempDir tmp("pylimer_writer_failure");
  constexpr int nAtoms = 5000;
  std::vector<pe::AtomId> ids;
  std::vector<double> coordinates;
  for (int i = 0; i < nAtoms; ++i) {
    ids.push_back(i + 1);
    coordinates.push_back(std::fmod(i * 0.6180339887498949, 1.));
  }
  const std::vector<int> ones(static_cast<size_t>(nAtoms), 1);
  pe::Universe universe(1., 1., 1.);
  universe.addAtoms(
    ids, ones, coordinates, coordinates, coordinates, ones, ones, ones);

  std::vector<std::string> names = { "full.data" };
#ifdef PYLIMER_HAS_ZLIB
  names.emplace_back("full.data.gz");
#endif
#ifdef PYLIMER_HAS_ZSTD
  names.emplace_back("full.data.zst");
#endif
  for (const std::string& name : names) {
    CAPTURE(name);
    bool hasThrown = false;
    // simulate a full disk. No assertions meanwhile, as these may write, too
    rlimit previousLimit{};
    REQUIRE(getrlimit(RLIMIT_FSIZE, &previousLimit) == 0);
    rlimit limit = previousLimit;
    limit.rlim_cur = 4096;
    void (*const previousHandler)(int) = std::signal(SIGXFSZ, SIG_IGN);
    setrlimit(RLIMIT_FSIZE, &limit);
    try {
      pu::DataFileWriter writer(universe);
      writer.writeToFile((tmp.dir / name).string());
    } catch (const std::runtime_error&) {
      hasThrown = true;
    }
    setrlimit(RLIMIT_FSIZE, &previousLimit);
    std::signal(SIGXFSZ, previousHandler);
    CHECK(hasThrown);
  }
}
#endif
