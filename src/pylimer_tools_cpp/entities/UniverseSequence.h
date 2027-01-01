#ifndef UNIVERSE_SEQ_H
#define UNIVERSE_SEQ_H

#include "../io/DataFileParser.h"
#include "../io/DumpFileParser.h"
#include "Universe.h"
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace pylimer_tools::entities {

/**
 * @brief Policy for handling non-monotonic (decreasing) timesteps in
 * trajectory lag-time calculations.
 */
enum class TimestepResetPolicy
{
  THROW,
  USE_AFTER_LAST_RESET
};

/**
 * @brief A sequence of universes, read lazily from LAMMPS output files
 *
 * The public methods lock the sequence, as also the reading ones change its
 * caches: the Python bindings call them without the GIL.
 */
class UniverseSequence
{
public:
  void initializeFromDumpFile(const std::string& initialStructureFile,
                              const std::string& dumpFile);
  void initializeFromDataSequence(const std::vector<std::string>& dataFiles);
  Universe next();
  Universe atIndex(size_t index);
  void resetIterator();
  [[nodiscard]] size_t getLength() const;
  void forgetAtIndex(size_t index);
  std::vector<Universe> getAll();

  void setDataFileAtomStyle(
    const std::vector<pylimer_tools::utils::AtomStyle>& dataFileAtomStyle);

  // computations
  std::unordered_map<int64_t, double> computeMsdForAtomProperties(
    const std::vector<AtomId>& atomIds,
    const std::string& x,
    const std::string& y,
    const std::string& z,
    int nrOfOrigins = -1,
    bool reduceMemory = false,
    int64_t maxTau = -1,
    TimestepResetPolicy timestepResetPolicy = TimestepResetPolicy::THROW);
  std::unordered_map<int64_t, double> computeMsdForAtoms(
    const std::vector<AtomId>& atomIds,
    int nrOfOrigins = -1,
    bool reduceMemory = false,
    int64_t maxTau = -1,
    TimestepResetPolicy timestepResetPolicy = TimestepResetPolicy::THROW);
  std::unordered_map<int64_t, double> computeDistanceAutocorrelationFromToAtoms(
    const std::vector<AtomId>& atomIdsFrom,
    const std::vector<AtomId>& atomIdsTo,
    int nrOfOrigins = -1,
    bool reduceMemory = false,
    int64_t maxTau = -1,
    TimestepResetPolicy timestepResetPolicy = TimestepResetPolicy::THROW);
  std::vector<double> computeDistanceFromToAtoms(
    const std::vector<AtomId>& atomIdsFrom,
    const std::vector<AtomId>& atomIdsTo,
    bool reduceMemory = false);
  std::vector<Eigen::Vector3d> computeVectorFromToAtoms(
    const std::vector<AtomId>& atomIdsFrom,
    const std::vector<AtomId>& atomIdsTo,
    bool reduceMemory = false);

protected:
  // recursive, since the public methods call each other
  mutable std::recursive_mutex mutex;
  size_t index = 0; // current index of the iterator
  size_t length = 0;
  bool modeDataFiles = false;
  std::unordered_map<size_t, Universe> universeCache;
  std::vector<std::string> dataFiles;
  pylimer_tools::utils::DataFileParser dataFileParser;
  pylimer_tools::utils::DumpFileParser dumpFileParser;
  std::vector<pylimer_tools::utils::AtomStyle> dataFileAtomStyle;
  std::unordered_map<AtomId, int> dataFileAtomIdToType;
  std::vector<AtomId> initialDataAtomIds;
  bool initialIdsContiguousOneBased = true;
  std::unordered_map<AtomId, VertexIdx> initialIdToVertex;
  std::shared_ptr<BondGraph> sharedInitialGraph;
  AngleList initialAngles;
  DihedralList initialDihedrals;

  void reset();
  void buildInitialGraphCache();
  [[nodiscard]] std::optional<Box> makeFallbackBox() const;
  std::vector<int64_t> readValidatedTimesteps(
    size_t& startingIndexOut,
    TimestepResetPolicy timestepResetPolicy);
  [[nodiscard]] Universe readDataFile(const std::string& filePath) const;
  [[nodiscard]] Universe readDataFileAtIndex(const size_t index) const;
  Universe readDumpFileAtIndex(const size_t index);

  std::unordered_map<int64_t, double> computeMsdForAtomsFromDataFiles(
    const std::vector<AtomId>& atomIds,
    int nrOfOrigins,
    bool reduceMemory,
    int64_t maxTau);
  std::unordered_map<int64_t, double> computeMsdForAtomsFromDumpFile(
    const std::vector<AtomId>& atomIds,
    int nrOfOrigins,
    bool reduceMemory,
    int64_t maxTau,
    TimestepResetPolicy timestepResetPolicy);
};
}

#endif
