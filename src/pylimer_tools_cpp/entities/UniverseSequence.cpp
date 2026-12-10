#include "UniverseSequence.h"
#include "../io/DataFileParser.h"
#include "../io/DumpFileParser.h"
#include "../utils/LammpsAtomStyle.h"
#include "../utils/VectorUtils.h"
#include "Universe.h"
#include <Eigen/Dense>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::entities {

namespace {
  std::vector<AtomId> toAtomIds(const std::vector<long int>& ids)
  {
    return std::vector<AtomId>(ids.begin(), ids.end());
  }

  size_t computeStepSize(const size_t nFrames, const int nrOfOrigins)
  {
    if (nrOfOrigins <= 0) {
      return 1;
    }
    const double rawStepSize = std::floor(static_cast<double>(nFrames) /
                                          static_cast<double>(nrOfOrigins));
    return std::max<size_t>(1, static_cast<size_t>(std::max(0.0, rawStepSize)));
  }

  std::unordered_map<long int, double> averageVectorMap(
    const std::unordered_map<long int, std::vector<double>>& results)
  {
    std::unordered_map<long int, double> actualMeans;
    actualMeans.reserve(results.size());
    for (const std::pair<const long int, std::vector<double>>& resultPair :
         results) {
      const std::vector<double>& values = resultPair.second;
      if (values.empty()) {
        continue;
      }
      actualMeans[resultPair.first] =
        Eigen::Map<const Eigen::VectorXd, Eigen::Unaligned>(
          values.data(), static_cast<Eigen::Index>(values.size()))
          .mean();
    }
    return actualMeans;
  }

  std::unordered_map<long int, double> computePairwiseMsdMeans(
    const std::vector<Eigen::VectorXd>& coordinates,
    const std::vector<long int>& timeSteps,
    const size_t startingIndex,
    const size_t totalLength,
    const size_t numAtoms,
    const int nrOfOrigins,
    const int maxTau,
    const std::string& filePathForWarning = "")
  {
    if (totalLength <= startingIndex || numAtoms == 0) {
      return {};
    }
    std::unordered_map<long int, std::vector<double>> results;
    results.reserve(totalLength - startingIndex);

    const size_t stepSize =
      computeStepSize(totalLength - startingIndex, nrOfOrigins);
    const double invNumAtoms = 1.0 / static_cast<double>(numAtoms);
    for (size_t parentUniverseIdx = startingIndex;
         parentUniverseIdx < totalLength;
         parentUniverseIdx += stepSize) {
      for (size_t universeIdx = parentUniverseIdx + 1;
           universeIdx < totalLength;
           ++universeIdx) {
        const long int deltaT =
          timeSteps[universeIdx] - timeSteps[parentUniverseIdx];
        if (deltaT < 0 && !filePathForWarning.empty()) {
          std::cerr << "Encountered a negative delta time-step for universes "
                    << universeIdx << " (" << timeSteps[universeIdx] << ")"
                    << " and " << parentUniverseIdx << " ("
                    << timeSteps[parentUniverseIdx] << ") in file "
                    << filePathForWarning << std::endl;
        }

        // Skip if deltaT exceeds maxTau for better statistics
        if (deltaT > maxTau && maxTau >= 0) {
          continue;
        }

        const double localMean =
          (coordinates[universeIdx - startingIndex] -
           coordinates[parentUniverseIdx - startingIndex])
            .squaredNorm() *
          invNumAtoms;
        results[deltaT].push_back(localMean);
      }
      std::cout << "Universe " << parentUniverseIdx
                << " as basis has been handled." << std::endl;
    }

    return averageVectorMap(results);
  }

  inline Eigen::Vector3d unwrappedCoordFromSoA(
    const pylimer_tools::utils::DumpFrameSoA& frame,
    const size_t rowIdx)
  {
    const Eigen::Index base = static_cast<Eigen::Index>(rowIdx) * 3;
    return Eigen::Vector3d(frame.coords[base],
                           frame.coords[base + 1],
                           frame.coords[base + 2]) +
           frame.box.getImageOffset(
             frame.nx[rowIdx], frame.ny[rowIdx], frame.nz[rowIdx]);
  }

  void resolveSingleIdList(const std::vector<AtomId>& frameIds,
                           const std::vector<long int>& queryIds,
                           std::vector<AtomId>& prevFrameIds,
                           std::vector<size_t>& outIndices)
  {
    const size_t nFrame = frameIds.size();
    const size_t nQuery = queryIds.size();
    if (outIndices.size() == nQuery && prevFrameIds.size() == nFrame &&
        (nFrame == 0 || std::memcmp(frameIds.data(),
                                    prevFrameIds.data(),
                                    nFrame * sizeof(AtomId)) == 0)) {
      return;
    }

    outIndices.resize(nQuery);
    bool contiguousOneBased = true;
    for (size_t j = 0; j < nFrame; ++j) {
      if (frameIds[j] != static_cast<AtomId>(j + 1)) {
        contiguousOneBased = false;
        break;
      }
    }

    if (contiguousOneBased) {
      for (size_t j = 0; j < nQuery; ++j) {
        const long int qId = queryIds[j];
        if (qId < 1 || static_cast<size_t>(qId) > nFrame) {
          throw std::out_of_range("Atom ID " + std::to_string(qId) +
                                  " not found in dump frame.");
        }
        outIndices[j] = static_cast<size_t>(qId - 1);
      }
    } else {
      std::unordered_map<long int, size_t> idToRow;
      idToRow.reserve(nFrame);
      for (size_t j = 0; j < nFrame; ++j) {
        idToRow[static_cast<long int>(frameIds[j])] = j;
      }
      for (size_t j = 0; j < nQuery; ++j) {
        outIndices[j] = idToRow.at(queryIds[j]);
      }
    }
    prevFrameIds = frameIds;
  }

  void resolvePairIdLists(const std::vector<AtomId>& frameIds,
                          const std::vector<long int>& queryFrom,
                          const std::vector<long int>& queryTo,
                          std::vector<AtomId>& prevFrameIds,
                          std::vector<size_t>& outFromIdx,
                          std::vector<size_t>& outToIdx)
  {
    const size_t nFrame = frameIds.size();
    const size_t nPairs = queryFrom.size();
    if (outFromIdx.size() == nPairs && outToIdx.size() == nPairs &&
        prevFrameIds.size() == nFrame &&
        (nFrame == 0 || std::memcmp(frameIds.data(),
                                    prevFrameIds.data(),
                                    nFrame * sizeof(AtomId)) == 0)) {
      return;
    }

    outFromIdx.resize(nPairs);
    outToIdx.resize(nPairs);
    bool contiguousOneBased = true;
    for (size_t j = 0; j < nFrame; ++j) {
      if (frameIds[j] != static_cast<AtomId>(j + 1)) {
        contiguousOneBased = false;
        break;
      }
    }

    if (contiguousOneBased) {
      for (size_t j = 0; j < nPairs; ++j) {
        const long int idFrom = queryFrom[j];
        const long int idTo = queryTo[j];
        if (idFrom < 1 || static_cast<size_t>(idFrom) > nFrame) {
          throw std::out_of_range("Atom ID " + std::to_string(idFrom) +
                                  " not found in dump frame.");
        }
        if (idTo < 1 || static_cast<size_t>(idTo) > nFrame) {
          throw std::out_of_range("Atom ID " + std::to_string(idTo) +
                                  " not found in dump frame.");
        }
        outFromIdx[j] = static_cast<size_t>(idFrom - 1);
        outToIdx[j] = static_cast<size_t>(idTo - 1);
      }
    } else {
      std::unordered_map<long int, size_t> idToRow;
      idToRow.reserve(nFrame);
      for (size_t j = 0; j < nFrame; ++j) {
        idToRow[static_cast<long int>(frameIds[j])] = j;
      }
      for (size_t j = 0; j < nPairs; ++j) {
        outFromIdx[j] = idToRow.at(queryFrom[j]);
        outToIdx[j] = idToRow.at(queryTo[j]);
      }
    }
    prevFrameIds = frameIds;
  }
} // namespace

void
UniverseSequence::buildInitialGraphCache()
{
  const std::vector<long int>& dfIds = this->dataFileParser.getAtomIds();
  const size_t nInitial = dfIds.size();
  this->initialDataAtomIds.resize(nInitial);
  this->initialIdsContiguousOneBased = true;
  for (size_t i = 0; i < nInitial; ++i) {
    const AtomId id = static_cast<AtomId>(dfIds[i]);
    this->initialDataAtomIds[i] = id;
    if (id != static_cast<AtomId>(i + 1)) {
      this->initialIdsContiguousOneBased = false;
    }
  }

  this->initialIdToVertex.clear();
  if (!this->initialIdsContiguousOneBased) {
    this->initialIdToVertex.reserve(nInitial);
    for (size_t i = 0; i < nInitial; ++i) {
      if (!this->initialIdToVertex
             .emplace(this->initialDataAtomIds[i], static_cast<VertexIdx>(i))
             .second) {
        throw std::invalid_argument(
          "Atom ids must be unique; duplicate ID " +
          std::to_string(this->initialDataAtomIds[i]) +
          " found in initial data file.");
      }
    }
  }

  auto tryFindInitial =
    [this, nInitial](const AtomId id) -> std::optional<VertexIdx> {
    if (this->initialIdsContiguousOneBased) {
      if (id >= 1 && static_cast<size_t>(id) <= nInitial) {
        return static_cast<VertexIdx>(id - 1);
      }
      return std::nullopt;
    }
    const std::unordered_map<AtomId, VertexIdx>::const_iterator it =
      this->initialIdToVertex.find(id);
    if (it != this->initialIdToVertex.end()) {
      return it->second;
    }
    return std::nullopt;
  };

  std::shared_ptr<BondGraph> graph = std::make_shared<BondGraph>();
  graph->nrOfVertices = nInitial;
  const std::vector<long int>& bondFrom = this->dataFileParser.getBondFrom();
  const std::vector<long int>& bondTo = this->dataFileParser.getBondTo();
  const std::vector<int>& bondTypes = this->dataFileParser.getBondTypes();
  const size_t nBonds = bondFrom.size();
  graph->edgeFrom.reserve(nBonds);
  graph->edgeTo.reserve(nBonds);
  const bool hasBondTypes = (bondTypes.size() == nBonds);
  if (hasBondTypes) {
    graph->edgeTypes.reserve(nBonds);
  }
  for (size_t b = 0; b < nBonds; ++b) {
    const std::optional<VertexIdx> u =
      tryFindInitial(static_cast<AtomId>(bondFrom[b]));
    const std::optional<VertexIdx> v =
      u.has_value() ? tryFindInitial(static_cast<AtomId>(bondTo[b]))
                    : std::nullopt;
    if (u.has_value() && v.has_value()) {
      graph->edgeFrom.push_back(*u);
      graph->edgeTo.push_back(*v);
      if (hasBondTypes) {
        graph->edgeTypes.push_back(static_cast<int32_t>(bondTypes[b]));
      }
    }
  }
  this->sharedInitialGraph = std::move(graph);
}

void
UniverseSequence::initializeFromDumpFile(
  const std::string& initialStructureDataFile,
  const std::string& dumpFile)
{
  this->modeDataFiles = false;
  this->reset();

  this->dataFileParser = pylimer_tools::utils::DataFileParser();
  dataFileParser.read(initialStructureDataFile, this->dataFileAtomStyle);
  this->buildInitialGraphCache();

  this->dumpFileParser = pylimer_tools::utils::DumpFileParser(dumpFile);

  const size_t nrOfTimeSteps = dumpFileParser.getLength();
  this->universeCache.reserve(nrOfTimeSteps);

  this->length = nrOfTimeSteps;
}

void
UniverseSequence::initializeFromDataSequence(
  const std::vector<std::string>& newDataFiles)
{
  this->modeDataFiles = true;
  this->reset();
  this->dataFiles = newDataFiles;
  this->length = newDataFiles.size();
  this->universeCache.reserve(this->length);
}

Universe
UniverseSequence::next()
{
  return this->atIndex(this->index++);
}

Universe
UniverseSequence::atIndex(size_t idx)
{
  INVALIDARG_EXP_IFN(idx < this->length,
                     "Index (" + std::to_string(idx) +
                       ") larger than nr. of universes (" +
                       std::to_string(this->length) + ").");
  if (!pylimer_tools::utils::map_has_key(this->universeCache, idx)) {
    this->universeCache.emplace(idx,
                                this->modeDataFiles
                                  ? this->readDataFileAtIndex(idx)
                                  : this->readDumpFileAtIndex(idx));
  }
  return this->universeCache.at(idx);
}

void
UniverseSequence::setDataFileAtomStyle(
  const std::vector<pylimer_tools::utils::AtomStyle>& newDataFileAtomStyle)
{
  this->dataFileAtomStyle = newDataFileAtomStyle;
}

Universe
UniverseSequence::readDataFileAtIndex(const size_t universeIndex) const
{
  return this->readDataFile(this->dataFiles[universeIndex]);
}

std::optional<Box>
UniverseSequence::makeFallbackBox() const
{
  if (this->dataFileParser.getLx() > 0.0 &&
      this->dataFileParser.getLy() > 0.0 &&
      this->dataFileParser.getLz() > 0.0) {
    return this->dataFileParser.getBox();
  }
  return std::nullopt;
}

std::vector<long int>
UniverseSequence::readValidatedTimesteps(size_t& startingIndexOut)
{
  std::vector<long int> timeSteps = this->dumpFileParser.readTimeSteps();
  RUNTIME_EXP_IFN(
    timeSteps.size() >= this->getLength(),
    "Dump file seems inconsistent: read " + std::to_string(timeSteps.size()) +
      " time-steps, but expected " + std::to_string(this->getLength()) + ".");
  if (timeSteps.size() > this->getLength()) {
    std::cerr << "WARNING: Dump file is either inconsistent or still being "
                 "written to. Continuing with "
              << std::to_string(this->getLength()) << " instead of "
              << std::to_string(timeSteps.size()) << " time-steps. "
              << std::endl;
  }

  startingIndexOut = 0;
  for (size_t i = 1; i < this->getLength(); ++i) {
    if (timeSteps[i] < timeSteps[i - 1]) {
      startingIndexOut = i;
      std::cerr << "Correcting starting index due to time-step order to "
                << startingIndexOut << std::endl;
    }
  }
  return timeSteps;
}

std::pair<pylimer_tools::utils::ReadDumpFileSections, size_t>
UniverseSequence::readValidatedDumpTrajectory(
  const pylimer_tools::utils::ReadableDumpFileSections extraSections)
{
  const std::optional<Box> fallbackBox = this->makeFallbackBox();
  pylimer_tools::utils::ReadDumpFileSections sections =
    this->dumpFileParser.readDumpFileSections(
      pylimer_tools::utils::ReadableDumpFileSections::TIMESTEP |
        pylimer_tools::utils::ReadableDumpFileSections::ATOM |
        pylimer_tools::utils::ReadableDumpFileSections::BOX | extraSections,
      0,
      this->getLength(),
      fallbackBox);

  const std::vector<long int>& timeSteps = sections.timesteps;
  const std::vector<Box>& boxes = sections.boxes;
  const std::vector<std::vector<Atom>>& atoms = sections.atoms;

  RUNTIME_EXP_IFN(timeSteps.size() == boxes.size(),
                  "Dump file seems inconsistent: read " +
                    std::to_string(timeSteps.size()) + " time-steps, but " +
                    std::to_string(boxes.size()) + " boxes.");
  RUNTIME_EXP_IFN(timeSteps.size() == atoms.size(),
                  "Dump file seems inconsistent: read " +
                    std::to_string(timeSteps.size()) + " time-steps, but " +
                    std::to_string(atoms.size()) + " atoms.");
  if (pylimer_tools::utils::hasFlag(
        extraSections,
        pylimer_tools::utils::ReadableDumpFileSections::EXTRA_ATOM)) {
    RUNTIME_EXP_IFN(sections.extraAtomsData.size() == atoms.size(),
                    "Dump file seems inconsistent: read " +
                      std::to_string(sections.extraAtomsData.size()) +
                      " extra atom sets, but " + std::to_string(atoms.size()) +
                      " atoms.");
  }
  RUNTIME_EXP_IFN(
    timeSteps.size() >= this->getLength(),
    "Dump file seems inconsistent: read " + std::to_string(timeSteps.size()) +
      " time-steps, but expected " + std::to_string(this->getLength()) + ".");
  if (timeSteps.size() > this->getLength()) {
    std::cerr << "WARNING: Dump file is either inconsistent or still being "
                 "written to. Continuing with "
              << std::to_string(this->getLength()) << " instead of "
              << std::to_string(timeSteps.size()) << " time-steps. "
              << std::endl;
  }

  size_t startingIndex = 0;
  for (size_t i = 1; i < this->getLength(); ++i) {
    if (timeSteps[i] < timeSteps[i - 1]) {
      startingIndex = i;
      std::cerr << "Correcting starting index due to time-step order to "
                << startingIndex << std::endl;
    }
  }
  return { std::move(sections), startingIndex };
}

Universe
UniverseSequence::readDumpFileAtIndex(const size_t universeIndex)
{
  const std::optional<Box> fallbackBox = this->makeFallbackBox();

  pylimer_tools::utils::DumpFrameSoA frame =
    this->dumpFileParser.readDumpFrameSoA(
      universeIndex,
      pylimer_tools::utils::ReadableDumpFileSections::TIMESTEP |
        pylimer_tools::utils::ReadableDumpFileSections::BOX |
        pylimer_tools::utils::ReadableDumpFileSections::ATOM,
      fallbackBox);

  if (!frame.hasTimestep) {
    throw std::runtime_error(
      "Universe with index " + std::to_string(universeIndex) +
      " does not have enough data on its timestep. Is the file defect?");
  }

  if (!frame.hasAtoms) {
    throw std::runtime_error("Universe with index " +
                             std::to_string(universeIndex) +
                             " does not contain atom data.");
  }

  if (!frame.hasAtomPositionColumns) {
    throw std::runtime_error("Did not find neither positional atom "
                             "fields in atom data of dump file.");
  }

  std::shared_ptr<UniverseState> state = std::make_shared<UniverseState>();
  state->timestep = frame.timestep;
  if (frame.hasBox) {
    state->box = frame.box;
  } else if (fallbackBox.has_value()) {
    state->box = *fallbackBox;
  } else {
    throw std::runtime_error("Universe with index " +
                             std::to_string(universeIndex) +
                             " has no box bounds in dump or data file.");
  }

  const size_t nAtoms = frame.ids.size();
  const bool hasAtomIds = frame.hasAtomIdColumn;
  const bool hasAtomTypes = frame.hasAtomTypeColumn;

  if (!hasAtomTypes && hasAtomIds && this->dataFileAtomIdToType.empty()) {
    const std::vector<long int>& dfIds = this->dataFileParser.getAtomIds();
    const std::vector<int>& dfTypes = this->dataFileParser.getAtomTypes();
    this->dataFileAtomIdToType.reserve(dfIds.size());
    for (size_t k = 0; k < dfIds.size(); ++k) {
      this->dataFileAtomIdToType.emplace(dfIds[k], dfTypes[k]);
    }
  }

  AtomTable& atoms = state->atoms;
  atoms.coords = std::move(frame.coords);
  atoms.nx = std::move(frame.nx);
  atoms.ny = std::move(frame.ny);
  atoms.nz = std::move(frame.nz);

  if (hasAtomIds) {
    atoms.ids = std::move(frame.ids);
  } else {
    atoms.ids.resize(nAtoms);
    for (size_t j = 0; j < nAtoms; ++j) {
      atoms.ids[j] = static_cast<AtomId>(j);
    }
  }

  if (hasAtomTypes) {
    atoms.types = std::move(frame.types);
  } else if (hasAtomIds) {
    atoms.types.resize(nAtoms);
    for (size_t j = 0; j < nAtoms; ++j) {
      const long int atomId = static_cast<long int>(atoms.ids[j]);
      const std::unordered_map<long int, int>::const_iterator it =
        this->dataFileAtomIdToType.find(atomId);
      if (it == this->dataFileAtomIdToType.end()) {
        throw std::out_of_range("Atom ID " + std::to_string(atomId) +
                                " not found in initial data file.");
      }
      atoms.types[j] = static_cast<int32_t>(it->second);
    }
  } else {
    atoms.types.assign(nAtoms, -1);
  }

  if (this->sharedInitialGraph == nullptr) {
    this->buildInitialGraphCache();
  }

  const bool sameIdsAsInitial =
    (atoms.ids.size() == this->initialDataAtomIds.size()) &&
    (nAtoms == 0 || std::memcmp(atoms.ids.data(),
                                this->initialDataAtomIds.data(),
                                nAtoms * sizeof(AtomId)) == 0);

  if (sameIdsAsInitial) {
    atoms.idsAreContiguousOneBased = this->initialIdsContiguousOneBased;
    if (!this->initialIdsContiguousOneBased) {
      atoms.idToVertex = this->initialIdToVertex;
    }
    state->graph = this->sharedInitialGraph;
  } else {
    atoms.rebuildIdIndex();
    if (!atoms.idsAreContiguousOneBased && atoms.idToVertex.size() != nAtoms) {
      throw std::invalid_argument("Atom ids in dump frame must be unique.");
    }
    BondGraph& frameGraph = state->ensureUniqueGraph();
    frameGraph.nrOfVertices = nAtoms;
    const std::vector<long int>& bondFrom = this->dataFileParser.getBondFrom();
    const std::vector<long int>& bondTo = this->dataFileParser.getBondTo();
    const std::vector<int>& bondTypes = this->dataFileParser.getBondTypes();
    const size_t nBonds = bondFrom.size();
    frameGraph.edgeFrom.reserve(nBonds);
    frameGraph.edgeTo.reserve(nBonds);
    const bool hasBondTypes = (bondTypes.size() == nBonds);
    if (hasBondTypes) {
      frameGraph.edgeTypes.reserve(nBonds);
    }
    for (size_t b = 0; b < nBonds; ++b) {
      const std::optional<VertexIdx> u =
        atoms.tryFindVertex(static_cast<AtomId>(bondFrom[b]));
      const std::optional<VertexIdx> v =
        u.has_value() ? atoms.tryFindVertex(static_cast<AtomId>(bondTo[b]))
                      : std::nullopt;
      if (u.has_value() && v.has_value()) {
        frameGraph.edgeFrom.push_back(*u);
        frameGraph.edgeTo.push_back(*v);
        if (hasBondTypes) {
          frameGraph.edgeTypes.push_back(static_cast<int32_t>(bondTypes[b]));
        }
      }
    }
  }

  state->massPerType = this->dataFileParser.getMasses();
  return Universe(std::move(state));
}

Universe
UniverseSequence::readDataFile(const std::string& filePath) const
{
  pylimer_tools::utils::DataFileParser fileParser =
    pylimer_tools::utils::DataFileParser();
  fileParser.read(filePath, this->dataFileAtomStyle);
  Universe universe = Universe(fileParser.getBox());
  universe.addAtoms(toAtomIds(fileParser.getAtomIds()),
                    fileParser.getAtomTypes(),
                    fileParser.getAtomX(),
                    fileParser.getAtomY(),
                    fileParser.getAtomZ(),
                    fileParser.getAtomNx(),
                    fileParser.getAtomNy(),
                    fileParser.getAtomNz(),
                    fileParser.getAdditionalAtomData());
  universe.addBonds(static_cast<size_t>(fileParser.getNrOfBonds()),
                    toAtomIds(fileParser.getBondFrom()),
                    toAtomIds(fileParser.getBondTo()),
                    fileParser.getBondTypes(),
                    false,
                    false);
  universe.setMasses(fileParser.getMasses());
  if (fileParser.getNrOfAngles() > 0) {
    universe.addAngles(toAtomIds(fileParser.getAngleFrom()),
                       toAtomIds(fileParser.getAngleVia()),
                       toAtomIds(fileParser.getAngleTo()),
                       fileParser.getAngleTypes());
  }
  if (fileParser.getNrOfDihedralAngles() > 0) {
    universe.addDihedralAngles(toAtomIds(fileParser.getDihedralAngleFrom()),
                               toAtomIds(fileParser.getDihedralAngleVia1()),
                               toAtomIds(fileParser.getDihedralAngleVia2()),
                               toAtomIds(fileParser.getDihedralAngleTo()),
                               fileParser.getDihedralAngleTypes());
  }

  return universe;
}

std::vector<Universe>
UniverseSequence::getAll()
{
  std::vector<Universe> results;
  results.reserve(this->getLength());
  for (size_t i = 0; i < this->getLength(); ++i) {
    results.push_back(this->atIndex(i));
  }
  return results;
}

void
UniverseSequence::forgetAtIndex(const size_t idx)
{
  if (!this->modeDataFiles) {
    this->dumpFileParser.forgetAt(idx);
  }
  if (pylimer_tools::utils::map_has_key(this->universeCache, idx)) {
    this->universeCache.erase(idx);
  }
}

std::vector<double>
UniverseSequence::computeDistanceFromToAtoms(
  const std::vector<long int>& atomIdsFrom,
  const std::vector<long int>& atomIdsTo,
  const bool reduceMemory)
{
  if (this->modeDataFiles) {
    throw std::runtime_error("Datafiles R_ee not implemented yet.");
  }

  INVALIDARG_EXP_IFN(atomIdsFrom.size() == atomIdsTo.size(),
                     "Same size from and to is required.");

  size_t startingIndex = 0;
  static_cast<void>(this->readValidatedTimesteps(startingIndex));
  const std::optional<Box> fallbackBox = this->makeFallbackBox();

  const size_t numFrames =
    this->getLength() > startingIndex ? (this->getLength() - startingIndex) : 0;
  const size_t pairsPerFrame = atomIdsTo.size();
  std::vector<double> results(numFrames * pairsPerFrame);
  if (numFrames == 0) {
    return results;
  }

  constexpr pylimer_tools::utils::ReadableDumpFileSections frameSections =
    pylimer_tools::utils::ReadableDumpFileSections::BOX |
    pylimer_tools::utils::ReadableDumpFileSections::ATOM;

  auto processFrame = [&](const size_t f,
                          std::vector<AtomId>& prevIds,
                          std::vector<size_t>& fromRows,
                          std::vector<size_t>& toRows) {
    const std::pair<size_t, size_t> byteRange =
      this->dumpFileParser.getFrameByteRange(startingIndex + f);
    const pylimer_tools::utils::DumpFrameSoA frame =
      this->dumpFileParser.readDumpFrameSoAByByteRange(
        byteRange.first, byteRange.second, frameSections, fallbackBox);
    resolvePairIdLists(
      frame.ids, atomIdsFrom, atomIdsTo, prevIds, fromRows, toRows);
    for (size_t j = 0; j < pairsPerFrame; ++j) {
      results[f * pairsPerFrame + j] =
        (unwrappedCoordFromSoA(frame, toRows[j]) -
         unwrappedCoordFromSoA(frame, fromRows[j]))
          .norm();
    }
  };

#ifdef OPENMP_FOUND
  if (!reduceMemory && numFrames > 4) {
    std::atomic<bool> hasError{ false };
    std::string errorMessage;
#pragma omp parallel
    {
      std::vector<AtomId> prevIds;
      std::vector<size_t> fromRows;
      std::vector<size_t> toRows;
#pragma omp for schedule(dynamic)
      for (size_t f = 0; f < numFrames; ++f) {
        if (hasError.load(std::memory_order_relaxed)) {
          continue;
        }
        try {
          processFrame(f, prevIds, fromRows, toRows);
        } catch (const std::exception& ex) {
          if (!hasError.exchange(true, std::memory_order_acq_rel)) {
#pragma omp critical
            {
              errorMessage = ex.what();
            }
          }
        }
      }
    }
    if (hasError.load(std::memory_order_acquire)) {
      throw std::runtime_error(errorMessage);
    }
    return results;
  }
#endif

  std::vector<AtomId> prevIds;
  std::vector<size_t> fromRows;
  std::vector<size_t> toRows;
  for (size_t f = 0; f < numFrames; ++f) {
    processFrame(f, prevIds, fromRows, toRows);
  }
  return results;
}

std::vector<Eigen::Vector3d>
UniverseSequence::computeVectorFromToAtoms(
  const std::vector<long int>& atomIdsFrom,
  const std::vector<long int>& atomIdsTo,
  const bool reduceMemory)
{
  if (this->modeDataFiles) {
    throw std::runtime_error("Datafiles R_ee not implemented yet.");
  }

  INVALIDARG_EXP_IFN(atomIdsFrom.size() == atomIdsTo.size(),
                     "Same size from and to is required.");

  size_t startingIndex = 0;
  static_cast<void>(this->readValidatedTimesteps(startingIndex));
  const std::optional<Box> fallbackBox = this->makeFallbackBox();

  const size_t numFrames =
    this->getLength() > startingIndex ? (this->getLength() - startingIndex) : 0;
  const size_t pairsPerFrame = atomIdsTo.size();
  std::vector<Eigen::Vector3d> results(numFrames * pairsPerFrame);
  if (numFrames == 0) {
    return results;
  }

  constexpr pylimer_tools::utils::ReadableDumpFileSections frameSections =
    pylimer_tools::utils::ReadableDumpFileSections::BOX |
    pylimer_tools::utils::ReadableDumpFileSections::ATOM;

  auto processFrame = [&](const size_t f,
                          std::vector<AtomId>& prevIds,
                          std::vector<size_t>& fromRows,
                          std::vector<size_t>& toRows) {
    const std::pair<size_t, size_t> byteRange =
      this->dumpFileParser.getFrameByteRange(startingIndex + f);
    const pylimer_tools::utils::DumpFrameSoA frame =
      this->dumpFileParser.readDumpFrameSoAByByteRange(
        byteRange.first, byteRange.second, frameSections, fallbackBox);
    resolvePairIdLists(
      frame.ids, atomIdsFrom, atomIdsTo, prevIds, fromRows, toRows);
    for (size_t j = 0; j < pairsPerFrame; ++j) {
      results[f * pairsPerFrame + j] =
        unwrappedCoordFromSoA(frame, toRows[j]) -
        unwrappedCoordFromSoA(frame, fromRows[j]);
    }
  };

#ifdef OPENMP_FOUND
  if (!reduceMemory && numFrames > 4) {
    std::atomic<bool> hasError{ false };
    std::string errorMessage;
#pragma omp parallel
    {
      std::vector<AtomId> prevIds;
      std::vector<size_t> fromRows;
      std::vector<size_t> toRows;
#pragma omp for schedule(dynamic)
      for (size_t f = 0; f < numFrames; ++f) {
        if (hasError.load(std::memory_order_relaxed)) {
          continue;
        }
        try {
          processFrame(f, prevIds, fromRows, toRows);
        } catch (const std::exception& ex) {
          if (!hasError.exchange(true, std::memory_order_acq_rel)) {
#pragma omp critical
            {
              errorMessage = ex.what();
            }
          }
        }
      }
    }
    if (hasError.load(std::memory_order_acquire)) {
      throw std::runtime_error(errorMessage);
    }
    return results;
  }
#endif

  std::vector<AtomId> prevIds;
  std::vector<size_t> fromRows;
  std::vector<size_t> toRows;
  for (size_t f = 0; f < numFrames; ++f) {
    processFrame(f, prevIds, fromRows, toRows);
  }
  return results;
}

std::unordered_map<long int, double>
UniverseSequence::computeDistanceAutocorrelationFromToAtoms(
  const std::vector<long int>& atomIdsFrom,
  const std::vector<long int>& atomIdsTo,
  const int nrOfOrigins,
  const bool reduceMemory)
{
  if (this->modeDataFiles) {
    throw std::runtime_error("Datafiles R_ee not implemented yet.");
  }

  INVALIDARG_EXP_IFN(atomIdsFrom.size() == atomIdsTo.size(),
                     "Same size from and to is required.");

  size_t startingIndex = 0;
  const std::vector<long int> timeSteps =
    this->readValidatedTimesteps(startingIndex);
  const std::optional<Box> fallbackBox = this->makeFallbackBox();

  const size_t numFrames =
    this->getLength() > startingIndex ? (this->getLength() - startingIndex) : 0;
  const size_t nPairs = atomIdsFrom.size();
  std::vector<Eigen::VectorXd> endToEndVectors(numFrames);

  constexpr pylimer_tools::utils::ReadableDumpFileSections frameSections =
    pylimer_tools::utils::ReadableDumpFileSections::BOX |
    pylimer_tools::utils::ReadableDumpFileSections::ATOM;

  auto processFrame = [&](const size_t f,
                          std::vector<AtomId>& prevIds,
                          std::vector<size_t>& fromRows,
                          std::vector<size_t>& toRows) {
    const std::pair<size_t, size_t> byteRange =
      this->dumpFileParser.getFrameByteRange(startingIndex + f);
    const pylimer_tools::utils::DumpFrameSoA frame =
      this->dumpFileParser.readDumpFrameSoAByByteRange(
        byteRange.first, byteRange.second, frameSections, fallbackBox);
    resolvePairIdLists(
      frame.ids, atomIdsFrom, atomIdsTo, prevIds, fromRows, toRows);
    Eigen::VectorXd localVec(static_cast<Eigen::Index>(3 * nPairs));
    for (size_t j = 0; j < nPairs; ++j) {
      localVec.segment<3>(static_cast<Eigen::Index>(3 * j)) =
        unwrappedCoordFromSoA(frame, toRows[j]) -
        unwrappedCoordFromSoA(frame, fromRows[j]);
    }
    endToEndVectors[f] = std::move(localVec);
  };

#ifdef OPENMP_FOUND
  if (!reduceMemory && numFrames > 4) {
    std::atomic<bool> hasError{ false };
    std::string errorMessage;
#pragma omp parallel
    {
      std::vector<AtomId> prevIds;
      std::vector<size_t> fromRows;
      std::vector<size_t> toRows;
#pragma omp for schedule(dynamic)
      for (size_t f = 0; f < numFrames; ++f) {
        if (hasError.load(std::memory_order_relaxed)) {
          continue;
        }
        try {
          processFrame(f, prevIds, fromRows, toRows);
        } catch (const std::exception& ex) {
          if (!hasError.exchange(true, std::memory_order_acq_rel)) {
#pragma omp critical
            {
              errorMessage = ex.what();
            }
          }
        }
      }
    }
    if (hasError.load(std::memory_order_acquire)) {
      throw std::runtime_error(errorMessage);
    }
  } else
#endif
  {
    std::vector<AtomId> prevIds;
    std::vector<size_t> fromRows;
    std::vector<size_t> toRows;
    for (size_t f = 0; f < numFrames; ++f) {
      processFrame(f, prevIds, fromRows, toRows);
    }
  }

  std::cout << "Assembled end-to-end vectors" << std::endl;

  std::unordered_map<long int, std::vector<double>> results;
  results.reserve(numFrames);
  const size_t stepSize = computeStepSize(numFrames, nrOfOrigins);
  for (size_t parent_universe_idx = startingIndex;
       parent_universe_idx < this->getLength();
       parent_universe_idx += stepSize) {

    for (size_t universe_idx = parent_universe_idx;
         universe_idx < this->getLength();
         ++universe_idx) {
      const long int delta_t =
        (timeSteps[universe_idx] - timeSteps[parent_universe_idx]);
      if (delta_t < 0) {
        std::cerr << "Encountered a negative delta time-step for universes "
                  << universe_idx << " (" << timeSteps[universe_idx] << ")"
                  << " and " << parent_universe_idx << " ("
                  << timeSteps[parent_universe_idx] << ") in file "
                  << this->dumpFileParser.getFilePath() << std::endl;
      }

      assert(static_cast<size_t>(
               endToEndVectors[universe_idx - startingIndex].size()) ==
             nPairs * 3);
      assert(static_cast<size_t>(
               endToEndVectors[parent_universe_idx - startingIndex].size()) ==
             nPairs * 3);
      const double localMean =
        (endToEndVectors[universe_idx - startingIndex].dot(
          endToEndVectors[parent_universe_idx - startingIndex])) /
        (static_cast<double>(nPairs));
      results[delta_t].push_back(localMean);
    }
    std::cout << "Universe " << parent_universe_idx
              << " as basis has been handled." << std::endl;
  }

  return averageVectorMap(results);
}

std::unordered_map<long int, double>
UniverseSequence::computeMsdForAtoms(const std::vector<long int>& atomIds,
                                     const int nrOfOrigins,
                                     const bool reduceMemory,
                                     const int max_tau)
{
  if (this->modeDataFiles) {
    return this->computeMsdForAtomsFromDataFiles(
      atomIds, nrOfOrigins, reduceMemory, max_tau);
  } else {
    return this->computeMsdForAtomsFromDumpFile(
      atomIds, nrOfOrigins, reduceMemory, max_tau);
  }
}

std::unordered_map<long int, double>
UniverseSequence::computeMsdForAtomProperties(
  const std::vector<long int>& atomIds,
  const std::string& x,
  const std::string& y,
  const std::string& z,
  const int nrOfOrigins,
  const bool reduceMemory,
  const int max_tau)
{
  RUNTIME_EXP_IFN(!this->modeDataFiles,
                  "UniverseSequence::computeMsdForAtomsFromDumpFile only "
                  "works with dump files, duh.");

  size_t startingIndex = 0;
  const std::vector<long int> timeSteps =
    this->readValidatedTimesteps(startingIndex);
  const std::optional<Box> fallbackBox = this->makeFallbackBox();

  const size_t numFrames =
    this->getLength() > startingIndex ? (this->getLength() - startingIndex) : 0;
  std::vector<Eigen::VectorXd> coordinates(numFrames);

  constexpr pylimer_tools::utils::ReadableDumpFileSections frameSections =
    pylimer_tools::utils::ReadableDumpFileSections::BOX |
    pylimer_tools::utils::ReadableDumpFileSections::ATOM |
    pylimer_tools::utils::ReadableDumpFileSections::EXTRA_ATOM;

  auto processFrame = [&](const size_t f,
                          std::vector<AtomId>& prevIds,
                          std::vector<size_t>& rowIndices) {
    const std::pair<size_t, size_t> byteRange =
      this->dumpFileParser.getFrameByteRange(startingIndex + f);
    const pylimer_tools::utils::DumpFrameSoA frame =
      this->dumpFileParser.readDumpFrameSoAByByteRange(
        byteRange.first, byteRange.second, frameSections, fallbackBox);
    resolveSingleIdList(frame.ids, atomIds, prevIds, rowIndices);
    const std::vector<double>& propX = frame.extraProps.at(x);
    const std::vector<double>& propY = frame.extraProps.at(y);
    const std::vector<double>& propZ = frame.extraProps.at(z);
    RUNTIME_EXP_IFN(propX.size() == frame.ids.size(), "Wrong size");
    RUNTIME_EXP_IFN(propY.size() == frame.ids.size(), "Wrong size");
    RUNTIME_EXP_IFN(propZ.size() == frame.ids.size(), "Wrong size");

    Eigen::VectorXd localCoordinates(
      static_cast<Eigen::Index>(3 * atomIds.size()));
    for (size_t j = 0; j < atomIds.size(); ++j) {
      const size_t row = rowIndices[j];
      localCoordinates.segment<3>(static_cast<Eigen::Index>(3 * j)) =
        Eigen::Vector3d(propX[row], propY[row], propZ[row]);
    }
    coordinates[f] = std::move(localCoordinates);
  };

#ifdef OPENMP_FOUND
  if (!reduceMemory && numFrames > 4) {
    std::atomic<bool> hasError{ false };
    std::string errorMessage;
#pragma omp parallel
    {
      std::vector<AtomId> prevIds;
      std::vector<size_t> rowIndices;
#pragma omp for schedule(dynamic)
      for (size_t f = 0; f < numFrames; ++f) {
        if (hasError.load(std::memory_order_relaxed)) {
          continue;
        }
        try {
          processFrame(f, prevIds, rowIndices);
        } catch (const std::exception& ex) {
          if (!hasError.exchange(true, std::memory_order_acq_rel)) {
#pragma omp critical
            {
              errorMessage = ex.what();
            }
          }
        }
      }
    }
    if (hasError.load(std::memory_order_acquire)) {
      throw std::runtime_error(errorMessage);
    }
  } else
#endif
  {
    std::vector<AtomId> prevIds;
    std::vector<size_t> rowIndices;
    for (size_t f = 0; f < numFrames; ++f) {
      processFrame(f, prevIds, rowIndices);
    }
  }

  std::cout << "Assembled coordinates" << std::endl;

  return computePairwiseMsdMeans(coordinates,
                                 timeSteps,
                                 startingIndex,
                                 this->getLength(),
                                 atomIds.size(),
                                 nrOfOrigins,
                                 max_tau,
                                 this->dumpFileParser.getFilePath());
}

std::unordered_map<long int, double>
UniverseSequence::computeMsdForAtomsFromDumpFile(
  const std::vector<long int>& atomIds,
  const int nrOfOrigins,
  const bool reduceMemory,
  const int max_tau)
{
  RUNTIME_EXP_IFN(!this->modeDataFiles,
                  "UniverseSequence::computeMsdForAtomsFromDumpFile only "
                  "works with dump files, duh.");

  size_t startingIndex = 0;
  const std::vector<long int> timeSteps =
    this->readValidatedTimesteps(startingIndex);
  const std::optional<Box> fallbackBox = this->makeFallbackBox();

  const size_t numFrames =
    this->getLength() > startingIndex ? (this->getLength() - startingIndex) : 0;
  std::vector<Eigen::VectorXd> coordinates(numFrames);

  constexpr pylimer_tools::utils::ReadableDumpFileSections frameSections =
    pylimer_tools::utils::ReadableDumpFileSections::BOX |
    pylimer_tools::utils::ReadableDumpFileSections::ATOM;

  auto processFrame = [&](const size_t f,
                          std::vector<AtomId>& prevIds,
                          std::vector<size_t>& rowIndices) {
    const std::pair<size_t, size_t> byteRange =
      this->dumpFileParser.getFrameByteRange(startingIndex + f);
    const pylimer_tools::utils::DumpFrameSoA frame =
      this->dumpFileParser.readDumpFrameSoAByByteRange(
        byteRange.first, byteRange.second, frameSections, fallbackBox);
    resolveSingleIdList(frame.ids, atomIds, prevIds, rowIndices);

    Eigen::VectorXd localCoordinates(
      static_cast<Eigen::Index>(3 * atomIds.size()));
    for (size_t j = 0; j < atomIds.size(); ++j) {
      localCoordinates.segment<3>(static_cast<Eigen::Index>(3 * j)) =
        unwrappedCoordFromSoA(frame, rowIndices[j]);
    }
    coordinates[f] = std::move(localCoordinates);
  };

#ifdef OPENMP_FOUND
  if (!reduceMemory && numFrames > 4) {
    std::atomic<bool> hasError{ false };
    std::string errorMessage;
#pragma omp parallel
    {
      std::vector<AtomId> prevIds;
      std::vector<size_t> rowIndices;
#pragma omp for schedule(dynamic)
      for (size_t f = 0; f < numFrames; ++f) {
        if (hasError.load(std::memory_order_relaxed)) {
          continue;
        }
        try {
          processFrame(f, prevIds, rowIndices);
        } catch (const std::exception& ex) {
          if (!hasError.exchange(true, std::memory_order_acq_rel)) {
#pragma omp critical
            {
              errorMessage = ex.what();
            }
          }
        }
      }
    }
    if (hasError.load(std::memory_order_acquire)) {
      throw std::runtime_error(errorMessage);
    }
  } else
#endif
  {
    std::vector<AtomId> prevIds;
    std::vector<size_t> rowIndices;
    for (size_t f = 0; f < numFrames; ++f) {
      processFrame(f, prevIds, rowIndices);
    }
  }

  std::cout << "Assembled coordinates" << std::endl;

  return computePairwiseMsdMeans(coordinates,
                                 timeSteps,
                                 startingIndex,
                                 this->getLength(),
                                 atomIds.size(),
                                 nrOfOrigins,
                                 max_tau,
                                 this->dumpFileParser.getFilePath());
}

std::unordered_map<long int, double>
UniverseSequence::computeMsdForAtomsFromDataFiles(
  const std::vector<long int>& atomIds,
  const int nrOfOrigins,
  const bool reduceMemory,
  const int max_tau)
{
  if (this->getLength() == 0 || atomIds.empty()) {
    return {};
  }

  std::vector<VertexIdx> vertexIds(atomIds.size());
  const pylimer_tools::entities::Universe initialUniverse = this->atIndex(0);
  const pylimer_tools::entities::Box box = initialUniverse.getBox();
  std::vector<Eigen::VectorXd> coordinates;
  coordinates.reserve(this->getLength());
  std::vector<long int> timeSteps;
  timeSteps.reserve(this->getLength());

  for (size_t universeIdx = 0; universeIdx < this->getLength(); ++universeIdx) {
    const pylimer_tools::entities::Universe currentUniverse =
      this->atIndex(universeIdx);
    RUNTIME_EXP_IFN(currentUniverse.getBox() == box,
                    "Boxes must be the same for all universes.");
    for (size_t i = 0; i < atomIds.size(); ++i) {
      vertexIds[i] =
        currentUniverse.getIdxByAtomId(static_cast<AtomId>(atomIds[i]));
    }
    coordinates.push_back(
      currentUniverse.getUnwrappedVertexCoordinates(vertexIds, box));
    timeSteps.push_back(currentUniverse.getTimestep());

    if (reduceMemory) {
      this->forgetAtIndex(universeIdx);
    }
  }

  // LAMMPS data files do not store explicit timesteps (all default to 0);
  // fall back to sequential frame indices when all timesteps are identical.
  if (std::adjacent_find(timeSteps.begin(),
                         timeSteps.end(),
                         std::not_equal_to<long int>()) == timeSteps.end()) {
    for (size_t i = 0; i < timeSteps.size(); ++i) {
      timeSteps[i] = static_cast<long int>(i);
    }
  }

  return computePairwiseMsdMeans(coordinates,
                                 timeSteps,
                                 0,
                                 this->getLength(),
                                 atomIds.size(),
                                 nrOfOrigins,
                                 max_tau);
}

void
UniverseSequence::resetIterator()
{
  this->index = 0;
}

size_t
UniverseSequence::getLength() const
{
  return this->length;
}

void
UniverseSequence::reset()
{
  this->universeCache.clear();
  this->dataFiles.clear();
  this->dataFileAtomIdToType.clear();
  this->initialDataAtomIds.clear();
  this->initialIdsContiguousOneBased = true;
  this->initialIdToVertex.clear();
  this->sharedInitialGraph.reset();
  this->length = 0;
  this->resetIterator();
}
} // namespace pylimer_tools::entities
