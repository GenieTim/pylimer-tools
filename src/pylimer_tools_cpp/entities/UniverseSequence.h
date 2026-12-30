#ifndef UNIVERSE_SEQ_H
#define UNIVERSE_SEQ_H

#include "../io/DataFileParser.h"
#include "../io/DumpFileParser.h"
#include "Universe.h"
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
  std::unordered_map<long int, double> computeMsdForAtomProperties(
    const std::vector<long int>& atomIds,
    const std::string& x,
    const std::string& y,
    const std::string& z,
    int nrOfOrigins = -1,
    bool reduceMemory = false,
    long int maxTau = -1,
    TimestepResetPolicy timestepResetPolicy = TimestepResetPolicy::THROW);
  std::unordered_map<long int, double> computeMsdForAtoms(
    const std::vector<long int>& atomIds,
    int nrOfOrigins = -1,
    bool reduceMemory = false,
    long int maxTau = -1,
    TimestepResetPolicy timestepResetPolicy = TimestepResetPolicy::THROW);
  std::unordered_map<long int, double>
  computeDistanceAutocorrelationFromToAtoms(
    const std::vector<long int>& atomIdsFrom,
    const std::vector<long int>& atomIdsTo,
    int nrOfOrigins = -1,
    bool reduceMemory = false,
    long int maxTau = -1,
    TimestepResetPolicy timestepResetPolicy = TimestepResetPolicy::THROW);
  std::vector<double> computeDistanceFromToAtoms(
    const std::vector<long int>& atomIdsFrom,
    const std::vector<long int>& atomIdsTo,
    bool reduceMemory = false);
  std::vector<Eigen::Vector3d> computeVectorFromToAtoms(
    const std::vector<long int>& atomIdsFrom,
    const std::vector<long int>& atomIdsTo,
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
  std::unordered_map<long int, int> dataFileAtomIdToType;
  std::vector<AtomId> initialDataAtomIds;
  bool initialIdsContiguousOneBased = true;
  std::unordered_map<AtomId, VertexIdx> initialIdToVertex;
  std::shared_ptr<BondGraph> sharedInitialGraph;
  AngleList initialAngles;
  DihedralList initialDihedrals;

  void reset();
  void buildInitialGraphCache();
  [[nodiscard]] std::optional<Box> makeFallbackBox() const;
  std::vector<long int> readValidatedTimesteps(
    size_t& startingIndexOut,
    TimestepResetPolicy timestepResetPolicy);
  [[nodiscard]] Universe readDataFile(const std::string& filePath) const;
  [[nodiscard]] Universe readDataFileAtIndex(const size_t index) const;
  Universe readDumpFileAtIndex(const size_t index);

  std::unordered_map<long int, double> computeMsdForAtomsFromDataFiles(
    const std::vector<long int>& atomIds,
    int nrOfOrigins,
    bool reduceMemory,
    long int maxTau);
  std::unordered_map<long int, double> computeMsdForAtomsFromDumpFile(
    const std::vector<long int>& atomIds,
    int nrOfOrigins,
    bool reduceMemory,
    long int maxTau,
    TimestepResetPolicy timestepResetPolicy);
};
}

#endif
