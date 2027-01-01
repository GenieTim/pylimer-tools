#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/io/AveFileReader.h"
#include "../../src/pylimer_tools_cpp/io/DataFileParser.h"
#include "../../src/pylimer_tools_cpp/io/DataFileWriter.h"
#include "../../src/pylimer_tools_cpp/io/DumpFileParser.h"
#include <catch2/benchmark/catch_benchmark_all.hpp>
#include <catch2/catch_test_macros.hpp>
#include <filesystem>
#include <fstream>
#include <string>

namespace pu = pylimer_tools::utils;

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

TEST_CASE("IO readers benchmark", "[benchmark][io_benchmark][.benchmark]")
{
  const size_t nDataAtoms = 50000;
  TempFileGuard dataTmp("pylimer_bench_data.out");
  {
    std::string buf;
    buf.reserve(nDataAtoms * 120);
    buf += "LAMMPS data file\n\n";
    buf += std::to_string(nDataAtoms) + " atoms\n";
    buf += std::to_string(nDataAtoms - 1) + " bonds\n";
    buf += "1 atom types\n1 bond types\n";
    buf += "0.0 100.0 xlo xhi\n0.0 100.0 ylo yhi\n0.0 100.0 zlo zhi\n\n";
    buf += "Masses\n\n1 1.0\n\nAtoms # full\n\n";
    for (size_t i = 1; i <= nDataAtoms; ++i) {
      buf += std::to_string(i) + " 1 1 0.1 1.25 2.5 3.75 0 0 0\n";
    }
    buf += "\nBonds\n\n";
    for (size_t i = 1; i < nDataAtoms; ++i) {
      buf += std::to_string(i) + " 1 " + std::to_string(i) + " " +
             std::to_string(i + 1) + "\n";
    }
    buf += "\nVelocities\n\n";
    for (size_t i = 1; i <= nDataAtoms; ++i) {
      buf += std::to_string(i) + " 0.01 -0.02 0.03\n";
    }
    dataTmp.writeBinary(buf);
  }

  const size_t nFrames = 5;
  const size_t nDumpAtoms = 20000;
  TempFileGuard dumpStdTmp("pylimer_bench_dump_std.lammpstrj");
  TempFileGuard dumpExtraTmp("pylimer_bench_dump_extra.lammpstrj");
  {
    std::string bufStd;
    std::string bufExtra;
    bufStd.reserve(nFrames * nDumpAtoms * 45);
    bufExtra.reserve(nFrames * nDumpAtoms * 50);
    for (size_t f = 0; f < nFrames; ++f) {
      const std::string hdr = "ITEM: TIMESTEP\n" + std::to_string(f * 1000) +
                              "\nITEM: NUMBER OF ATOMS\n" +
                              std::to_string(nDumpAtoms) +
                              "\nITEM: BOX BOUNDS pp pp pp\n"
                              "0.0 100.0\n0.0 100.0\n0.0 100.0\n";
      bufStd += hdr + "ITEM: ATOMS id type x y z ix iy iz\n";
      bufExtra += hdr + "ITEM: ATOMS id type xu yu zu vx vy vz\n";
      for (size_t i = 1; i <= nDumpAtoms; ++i) {
        bufStd += std::to_string(i) + " 1 1.25 2.5 3.75 0 1 -1\n";
        bufExtra += std::to_string(i) + " 1 1.25 2.5 3.75 0.1 -0.2 0.3\n";
      }
    }
    dumpStdTmp.writeBinary(bufStd);
    dumpExtraTmp.writeBinary(bufExtra);
  }

  TempFileGuard dumpSingleTmp("pylimer_bench_dump_single.lammpstrj");
  {
    std::string bufSingle;
    bufSingle.reserve(nDumpAtoms * 45);
    bufSingle += "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n" +
                 std::to_string(nDumpAtoms) +
                 "\nITEM: BOX BOUNDS pp pp pp\n"
                 "0.0 100.0\n0.0 100.0\n0.0 100.0\n"
                 "ITEM: ATOMS id type x y z ix iy iz\n";
    for (size_t i = 1; i <= nDumpAtoms; ++i) {
      bufSingle += std::to_string(i) + " 1 1.25 2.5 3.75 0 1 -1\n";
    }
    dumpSingleTmp.writeBinary(bufSingle);
  }

  const size_t nAveRows = 20000;
  TempFileGuard aveTmp("pylimer_bench_ave.txt");
  {
    std::string bufAve;
    bufAve.reserve(nAveRows * 45);
    bufAve += "# Time-averaged data\n# TimeStep c1 c2 c3 c4 c5\n";
    for (size_t i = 0; i < nAveRows; ++i) {
      bufAve += std::to_string(i * 10) + " 1.1 2.2 3.3 4.4 5.5\n";
    }
    aveTmp.writeBinary(bufAve);
  }

  BENCHMARK("DataFileParser::read (50k atoms full + bonds + velocities)")
  {
    pu::DataFileParser p;
    p.read(dataTmp.path.string(), pu::AtomStyle::FULL);
    return p.getNrOfAtoms();
  };

  BENCHMARK("DumpFileParser::readAtoms (5x20k standard format)")
  {
    pu::DumpFileParser p(dumpStdTmp.path.string());
    return p.readAtoms().size();
  };

  BENCHMARK("DumpFileParser::readDumpFileSections (5x20k extra cols)")
  {
    pu::DumpFileParser p(dumpExtraTmp.path.string());
    return p
      .readDumpFileSections(pu::ReadableDumpFileSections::TIMESTEP |
                            pu::ReadableDumpFileSections::BOX |
                            pu::ReadableDumpFileSections::ATOM |
                            pu::ReadableDumpFileSections::EXTRA_ATOM)
      .atoms.size();
  };

  BENCHMARK("DumpFileParser::read + getValuesForAt (20k atoms)")
  {
    pu::DumpFileParser p(dumpSingleTmp.path.string());
    p.read();
    return p.getValuesForAt<double>(0, "ATOMS", "x").size();
  };

  BENCHMARK("AveFileReader::getData (20k rows x 6 cols)")
  {
    pu::AveFileReader r(aveTmp.path.string());
    return r.getData()[0].size();
  };

  BENCHMARK("DumpFileParser::readDumpFrameSoA (5x20k standard format)")
  {
    pu::DumpFileParser p(dumpStdTmp.path.string());
    size_t total = 0;
    for (size_t f = 0; f < p.getLength(); ++f) {
      total += p.readDumpFrameSoA(f).ids.size();
    }
    return total;
  };

  pylimer_tools::entities::UniverseSequence writerSeq;
  writerSeq.setDataFileAtomStyle({ pu::AtomStyle::FULL });
  writerSeq.initializeFromDataSequence({ dataTmp.path.string() });
  const pylimer_tools::entities::Universe benchUniverse = writerSeq.atIndex(0);
  TempFileGuard dataOutTmp("pylimer_bench_data_out.out");

  BENCHMARK("DataFileWriter::writeToFile (50k atoms full + bonds + velocities)")
  {
    pu::DataFileWriter w(benchUniverse);
    w.configAtomStyle(pu::AtomStyle::FULL);
    w.configIncludeAngles(false);
    w.configIncludeDihedralAngles(false);
    w.configReindexAtoms(true);
    w.writeToFile(dataOutTmp.path.string());
    return benchUniverse.getNrOfAtoms();
  };

  BENCHMARK("UniverseSequence::atIndex (5x20k dump frames with shared graph)")
  {
    pylimer_tools::entities::UniverseSequence seq;
    seq.setDataFileAtomStyle({ pu::AtomStyle::FULL });
    seq.initializeFromDumpFile(dataTmp.path.string(), dumpStdTmp.path.string());
    size_t sum = 0;
    for (size_t f = 0; f < seq.getLength(); ++f) {
      sum += seq.atIndex(f).getNrOfAtoms();
    }
    return sum;
  };

  BENCHMARK("UniverseSequence::computeMsdForAtoms (5x20k dump frames, "
            "reduceMemory=true)")
  {
    pylimer_tools::entities::UniverseSequence seq;
    seq.setDataFileAtomStyle({ pu::AtomStyle::FULL });
    seq.initializeFromDumpFile(dataTmp.path.string(), dumpStdTmp.path.string());
    const std::vector<pylimer_tools::entities::AtomId> ids = {
      1, 100, 1000, 10000, 20000
    };
    return seq.computeMsdForAtoms(ids, 2, true, -1).size();
  };
}
