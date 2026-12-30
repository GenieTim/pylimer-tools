#include "UniverseSequence.h"
#include "../calc/FftCorrelation.h"
#include "../io/DataFileParser.h"
#include "../io/DumpFileParser.h"
#include "../utils/LammpsAtomStyle.h"
#include "../utils/ParallelExceptionGuard.h"
#include "../utils/VectorUtils.h"
#include "Universe.h"
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <deque>
#include <mutex>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::entities {

namespace {
  constexpr int kDefaultStreamingOrigins = 25;

  /** Buffers reused between the frames read by one thread */
  struct FrameScratch
  {
    std::vector<AtomId> ids; ///< Of the frame for which the rows were resolved
    std::vector<size_t> rowsA;
    std::vector<size_t> rowsB;
  };

#ifdef OPENMP_FOUND
  /**
   * Run `processFrame(f, scratch...)` for all frames in parallel (dynamic
   * schedule), with one default-constructed set of scratch objects per thread.
   * The first exception thrown is rethrown after the loop.
   */
  template<typename... Scratch, typename Fn>
  void parallelFrameLoop(const size_t numFrames, Fn&& processFrame)
  {
    pylimer_tools::utils::ParallelExceptionGuard errorGuard;
#pragma omp parallel
    {
      std::tuple<Scratch...> scratch;
#pragma omp for schedule(dynamic)
      for (size_t f = 0; f < numFrames; ++f) {
        errorGuard.run([&]() {
          std::apply([&](Scratch&... s) { processFrame(f, s...); }, scratch);
        });
      }
    }
    errorGuard.rethrowIfException();
  }
#endif

  /**
   * Iterate over dump frames `[startingIndex, startingIndex + numFrames)`,
   * optionally in parallel for uncompressed files with > 4 frames.
   */
  template<typename FrameFn>
  void forEachDumpFrame(
    pylimer_tools::utils::DumpFileParser& parser,
    const size_t startingIndex,
    const size_t numFrames,
    const pylimer_tools::utils::ReadableDumpFileSections sections,
    const std::optional<Box>& fallbackBox,
    const bool allowParallel,
    FrameFn&& fn)
  {
#ifdef OPENMP_FOUND
    if (allowParallel && numFrames > 4 && !parser.isCompressedFile()) {
      parallelFrameLoop<FrameScratch>(
        numFrames, [&](const size_t f, FrameScratch& scratch) {
          const std::pair<size_t, size_t> byteRange =
            parser.getFrameByteRange(startingIndex + f);
          const pylimer_tools::utils::DumpFrameSoA frame =
            parser.readDumpFrameSoAByByteRange(
              byteRange.first, byteRange.second, sections, fallbackBox);
          fn(f, frame, scratch);
        });
      return;
    }
#else
    static_cast<void>(allowParallel);
#endif

    FrameScratch scratch;
    for (size_t f = 0; f < numFrames; ++f) {
      const std::pair<size_t, size_t> byteRange =
        parser.getFrameByteRange(startingIndex + f);
      const pylimer_tools::utils::DumpFrameSoA frame =
        parser.readDumpFrameSoAByByteRange(
          byteRange.first, byteRange.second, sections, fallbackBox);
      fn(f, frame, scratch);
    }
  }

  void validateDumpFrameColumns(const pylimer_tools::utils::DumpFrameSoA& frame,
                                const size_t frameIdx,
                                const bool requirePositions)
  {
    if (!frame.hasAtoms) {
      throw std::runtime_error("Universe with index " +
                               std::to_string(frameIdx) +
                               " does not contain atom data.");
    }
    if (!frame.hasAtomIdColumn) {
      throw std::runtime_error("Dump frame at index " +
                               std::to_string(frameIdx) +
                               " is missing the required 'id' atom column.");
    }
    if (requirePositions && !frame.hasAtomPositionColumns) {
      throw std::runtime_error(
        "Dump frame at index " + std::to_string(frameIdx) +
        " is missing required positional atom columns (x/y/z, xu/yu/zu, "
        "xs/ys/zs, or xsu/ysu/zsu).");
    }
  }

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

  int resolveEffectiveNrOfOrigins(const int requestedNrOfOrigins,
                                  const bool useAllOrigins)
  {
    if (requestedNrOfOrigins > 0) {
      return requestedNrOfOrigins;
    }
    return useAllOrigins ? -1 : kDefaultStreamingOrigins;
  }

  /** The constant, positive timestep between consecutive frames, if any */
  std::optional<long int> findUniformTimestepSpacing(
    const std::span<const long int> timeSteps)
  {
    if (timeSteps.size() < 2) {
      return std::nullopt;
    }
    const long int dt = timeSteps[1] - timeSteps[0];
    for (size_t i = 1; i < timeSteps.size(); ++i) {
      if (dt <= 0 || timeSteps[i] - timeSteps[i - 1] != dt) {
        return std::nullopt;
      }
    }
    return dt;
  }

  /** How the lag averages combine the vectors of two frames */
  enum class LagKernel
  {
    SQUARED_DISTANCE,
    DOT_PRODUCT
  };

  double evaluateLagKernel(const LagKernel kernel,
                           const Eigen::VectorXd& a,
                           const Eigen::VectorXd& b)
  {
    return kernel == LagKernel::DOT_PRODUCT ? a.dot(b) : (a - b).squaredNorm();
  }

  class LagMeans
  {
  public:
    void add(const long int deltaT, const double value)
    {
      Entry& entry = this->entries_[deltaT];
      entry.sum += value;
      entry.count += 1;
    }

    [[nodiscard]] std::unordered_map<long int, double> finalize() const
    {
      std::unordered_map<long int, double> means;
      means.reserve(this->entries_.size());
      for (const std::pair<const long int, Entry>& item : this->entries_) {
        means.emplace(item.first,
                      item.second.sum / static_cast<double>(item.second.count));
      }
      return means;
    }

  private:
    struct Entry
    {
      double sum = 0.0;
      size_t count = 0;
    };
    std::unordered_map<long int, Entry> entries_;
  };

  /**
   * @brief Averages a kernel over frames that arrive one after the other,
   * keeping only the vectors of the time origins that are still needed.
   */
  class StreamingLagCorrelator
  {
  public:
    StreamingLagCorrelator(const LagKernel kernel,
                           const size_t numFrames,
                           const size_t numVectors,
                           const int nrOfOrigins,
                           const long int maxTau)
      : kernel_(kernel)
      , numFrames_(numFrames)
      , stepSize_(
          computeStepSize(numFrames,
                          resolveEffectiveNrOfOrigins(nrOfOrigins, false)))
      , invNumVectors_(1.0 / static_cast<double>(numVectors))
      , maxTau_(maxTau)
    {
    }

    void addFrame(const long int timestep, const Eigen::VectorXd& values)
    {
      while (!this->origins_.empty() && this->maxTau_ >= 0 &&
             (timestep - this->origins_.front().timestep) > this->maxTau_) {
        this->origins_.pop_front();
      }

      const size_t numOrigins = this->origins_.size();
      std::vector<double> kernelValues(numOrigins);
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (numOrigins > 1 &&                \
                                                values.size() > 10000)
#endif
      for (size_t i = 0; i < numOrigins; ++i) {
        kernelValues[i] =
          evaluateLagKernel(this->kernel_, values, this->origins_[i].values);
      }
      for (size_t i = 0; i < numOrigins; ++i) {
        this->means_.add(timestep - this->origins_[i].timestep,
                         kernelValues[i] * this->invNumVectors_);
      }

      if (this->frameIdx_ % this->stepSize_ == 0) {
        if (this->kernel_ == LagKernel::DOT_PRODUCT) {
          this->means_.add(0, values.squaredNorm() * this->invNumVectors_);
        }
        if (this->frameIdx_ + 1 < this->numFrames_) {
          this->origins_.push_back(ActiveOrigin{ timestep, values });
        }
      }
      ++this->frameIdx_;
    }

    [[nodiscard]] std::unordered_map<long int, double> finalize() const
    {
      return this->means_.finalize();
    }

  private:
    struct ActiveOrigin
    {
      long int timestep = 0;
      Eigen::VectorXd values;
    };

    LagKernel kernel_;
    size_t numFrames_;
    size_t stepSize_;
    double invNumVectors_;
    long int maxTau_;
    size_t frameIdx_ = 0;
    std::deque<ActiveOrigin> origins_;
    LagMeans means_;
  };

  /**
   * @brief Averages a kernel over all pairs of frames (or those of
   * `nrOfOrigins` origins), by FFT if possible.
   *
   * @param frames The vectors of each frame, as (x0, y0, z0, x1, ...)
   * @param timeSteps The timestep of each frame, non-decreasing
   */
  std::unordered_map<long int, double> computeLagMeans(
    const LagKernel kernel,
    const std::vector<Eigen::VectorXd>& frames,
    const std::span<const long int> timeSteps,
    const size_t numVectors,
    const int nrOfOrigins,
    const long int maxTau)
  {
    const size_t numFrames = frames.size();
    if (numFrames == 0 || numVectors == 0) {
      return {};
    }
    // the mean squared displacement vanishes trivially at lag 0
    const size_t firstLag = kernel == LagKernel::DOT_PRODUCT ? 0 : 1;

    const std::optional<long int> dt = findUniformTimestepSpacing(timeSteps);
    if (dt.has_value() && numFrames >= pylimer_tools::calc::kFftThreshold &&
        (nrOfOrigins <= 0 || nrOfOrigins >= static_cast<int>(numFrames))) {
      const Eigen::VectorXd means =
        kernel == LagKernel::DOT_PRODUCT
          ? pylimer_tools::calc::computeVectorAutocorrelationFFT(frames)
          : pylimer_tools::calc::computeTimeAveragedMSDFFT(frames);
      std::unordered_map<long int, double> results;
      results.reserve(numFrames);
      for (size_t lag = firstLag; lag < numFrames; ++lag) {
        const long int deltaT = static_cast<long int>(lag) * *dt;
        if (maxTau >= 0 && deltaT > maxTau) {
          break;
        }
        results.emplace(deltaT, means[static_cast<Eigen::Index>(lag)]);
      }
      return results;
    }

    const size_t stepSize = computeStepSize(
      numFrames, resolveEffectiveNrOfOrigins(nrOfOrigins, dt.has_value()));
    const size_t numOrigins = (numFrames + stepSize - 1) / stepSize;
    const double invNumVectors = 1.0 / static_cast<double>(numVectors);

    // Per-origin results are computed in parallel, then merged in origin
    // order so that the result does not depend on the number of threads.
    std::vector<std::vector<std::pair<long int, double>>> perOrigin(numOrigins);
#pragma omp parallel for schedule(dynamic) if (numOrigins > 1)
    for (size_t o = 0; o < numOrigins; ++o) {
      const size_t originIdx = o * stepSize;
      for (size_t f = originIdx + firstLag; f < numFrames; ++f) {
        const long int deltaT = timeSteps[f] - timeSteps[originIdx];
        if (maxTau >= 0 && deltaT > maxTau) {
          break;
        }
        perOrigin[o].emplace_back(
          deltaT,
          evaluateLagKernel(kernel, frames[f], frames[originIdx]) *
            invNumVectors);
      }
    }

    LagMeans means;
    for (const std::vector<std::pair<long int, double>>& values : perOrigin) {
      for (const std::pair<long int, double>& entry : values) {
        means.add(entry.first, entry.second);
      }
    }
    return means.finalize();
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

  /** The axes without any information on periodic crossings in the dump */
  inline std::array<bool, 3> temporalWrapAxes(
    const pylimer_tools::utils::DumpFrameSoA& frame)
  {
    return { !(frame.isCoordUnwrapped[0] || frame.hasImageFlagColumns[0]),
             !(frame.isCoordUnwrapped[1] || frame.hasImageFlagColumns[1]),
             !(frame.isCoordUnwrapped[2] || frame.hasImageFlagColumns[2]) };
  }

  inline bool anyAxisTrue(const std::array<bool, 3>& axes) noexcept
  {
    return axes[0] || axes[1] || axes[2];
  }

  /**
   * @brief Unwraps coordinates along the trajectory, assuming that no atom
   * moves by more than half a box length between two frames.
   */
  class TemporalUnwrapper
  {
  public:
    /** Unwrap `coords` in place, on the axes in `wrapAxes` */
    void advance(Eigen::VectorXd& coords,
                 const Box& box,
                 const std::array<bool, 3>& wrapAxes)
    {
      if (this->previousRaw_.size() == 0 || !anyAxisTrue(wrapAxes)) {
        this->previousRaw_ = coords;
        this->offset_.setZero(anyAxisTrue(wrapAxes) ? coords.size() : 0);
        return;
      }
      if (this->offset_.size() == 0) {
        this->offset_.setZero(coords.size());
      }
      const Eigen::VectorXd displacement = coords - this->previousRaw_;
      Eigen::VectorXd boxShift = displacement;
      box.handlePBC(boxShift);
      boxShift -= displacement;
      for (Eigen::Index c = 0; c < 3; ++c) {
        if (!wrapAxes[static_cast<size_t>(c)]) {
          boxShift(Eigen::seq(c, Eigen::placeholders::last, 3)).setZero();
        }
      }
      this->offset_ += boxShift;
      this->previousRaw_ = coords;
      coords += this->offset_;
    }

  private:
    Eigen::VectorXd previousRaw_;
    Eigen::VectorXd offset_; ///< Unwrapped minus raw; empty if zero
  };

  struct PropCoordMeta
  {
    bool isScaled = false;
    bool isWrappedPosition = false;
  };

  PropCoordMeta classifyPropertyCoord(const std::string& propName,
                                      const int axis)
  {
    const char axChar = (axis == 0) ? 'x' : ((axis == 1) ? 'y' : 'z');
    const std::string base(1, axChar);
    if (propName == base) {
      return { false, true };
    }
    if (propName == base + "s") {
      return { true, true };
    }
    if (propName == base + "su") {
      return { true, false };
    }
    return { false, false };
  }

  /**
   * @brief Find the rows of the atoms with ids `idsA` and `idsB`, into
   * `scratch.rowsA` and `scratch.rowsB`. Reuses those already in `scratch` if
   * the order of the atoms did not change.
   */
  void resolveIdLists(const std::vector<AtomId>& frameIds,
                      const std::vector<long int>& idsA,
                      const std::vector<long int>& idsB,
                      FrameScratch& scratch)
  {
    if (scratch.rowsA.size() == idsA.size() &&
        scratch.rowsB.size() == idsB.size() && scratch.ids == frameIds) {
      return;
    }

    const size_t nFrame = frameIds.size();
    bool contiguousOneBased = true;
    for (size_t j = 0; j < nFrame && contiguousOneBased; ++j) {
      contiguousOneBased = frameIds[j] == static_cast<AtomId>(j + 1);
    }
    std::unordered_map<long int, size_t> idToRow;
    if (!contiguousOneBased) {
      idToRow.reserve(nFrame);
      for (size_t j = 0; j < nFrame; ++j) {
        idToRow[static_cast<long int>(frameIds[j])] = j;
      }
    }

    const auto findRow = [&](const long int id) -> size_t {
      if (contiguousOneBased) {
        if (id >= 1 && static_cast<size_t>(id) <= nFrame) {
          return static_cast<size_t>(id - 1);
        }
      } else if (const auto it = idToRow.find(id); it != idToRow.end()) {
        return it->second;
      }
      throw std::out_of_range("Atom ID " + std::to_string(id) +
                              " not found in dump frame.");
    };
    scratch.rowsA.resize(idsA.size());
    std::ranges::transform(idsA, scratch.rowsA.begin(), findRow);
    scratch.rowsB.resize(idsB.size());
    std::ranges::transform(idsB, scratch.rowsB.begin(), findRow);
    scratch.ids = frameIds;
  }

  const std::vector<double>& requireExtraProperty(
    const pylimer_tools::utils::DumpFrameSoA& frame,
    const std::string& propName,
    const size_t frameIdx)
  {
    const std::unordered_map<std::string, std::vector<double>>::const_iterator
      it = frame.extraProps.find(propName);
    if (it == frame.extraProps.end()) {
      throw std::runtime_error(
        "Dump frame at index " + std::to_string(frameIdx) +
        " is missing requested atom property '" + propName + "'.");
    }
    if (it->second.size() != frame.ids.size()) {
      throw std::runtime_error(
        "Dump frame at index " + std::to_string(frameIdx) + " has property '" +
        propName + "' of length " + std::to_string(it->second.size()) +
        " but expected " + std::to_string(frame.ids.size()) + ".");
    }
    return it->second;
  }

  /** The options shared by all lag averages over a dump file */
  struct DumpLagAverageOptions
  {
    LagKernel kernel = LagKernel::SQUARED_DISTANCE;
    size_t numVectors = 0;
    int nrOfOrigins = -1;
    bool reduceMemory = false;
    long int maxTau = -1;
    pylimer_tools::utils::ReadableDumpFileSections sections =
      pylimer_tools::utils::ReadableDumpFileSections::BOX |
      pylimer_tools::utils::ReadableDumpFileSections::ATOM;
  };

  /**
   * @brief Average a kernel over pairs of frames of a dump file
   *
   * @param timeSteps The timesteps of all frames of the file
   * @param startingIndex The first frame to use
   * @param extract `extract(frame, frameIdx, scratch)` returns the vectors of a
   * frame, as (x0, y0, z0, x1, ...); called from several threads
   * @param getWrapAxes `getWrapAxes(frame)` returns the axes to unwrap in time
   */
  template<typename ExtractFn, typename WrapAxesFn>
  std::unordered_map<long int, double> computeDumpLagAverage(
    pylimer_tools::utils::DumpFileParser& parser,
    const std::span<const long int> timeSteps,
    const size_t startingIndex,
    const std::optional<Box>& fallbackBox,
    const DumpLagAverageOptions& options,
    const ExtractFn& extract,
    const WrapAxesFn& getWrapAxes)
  {
    if (startingIndex >= timeSteps.size() || options.numVectors == 0) {
      return {};
    }
    const std::span<const long int> usedTimeSteps =
      timeSteps.subspan(startingIndex);
    const size_t numFrames = usedTimeSteps.size();
    TemporalUnwrapper unwrapper;

    if (options.reduceMemory) {
      StreamingLagCorrelator correlator(options.kernel,
                                        numFrames,
                                        options.numVectors,
                                        options.nrOfOrigins,
                                        options.maxTau);
      forEachDumpFrame(
        parser,
        startingIndex,
        numFrames,
        options.sections,
        fallbackBox,
        false,
        [&](const size_t f,
            const pylimer_tools::utils::DumpFrameSoA& frame,
            FrameScratch& scratch) {
          Eigen::VectorXd values = extract(frame, startingIndex + f, scratch);
          unwrapper.advance(values, frame.box, getWrapAxes(frame));
          correlator.addFrame(usedTimeSteps[f], values);
        });
      return correlator.finalize();
    }

    std::vector<Eigen::VectorXd> values(numFrames);
    std::vector<Box> boxes(numFrames);
    std::vector<std::array<bool, 3>> wrapAxes(numFrames);
    forEachDumpFrame(parser,
                     startingIndex,
                     numFrames,
                     options.sections,
                     fallbackBox,
                     true,
                     [&](const size_t f,
                         const pylimer_tools::utils::DumpFrameSoA& frame,
                         FrameScratch& scratch) {
                       values[f] = extract(frame, startingIndex + f, scratch);
                       boxes[f] = frame.box;
                       wrapAxes[f] = getWrapAxes(frame);
                     });
    if (std::ranges::any_of(wrapAxes, anyAxisTrue)) {
      for (size_t f = 0; f < numFrames; ++f) {
        unwrapper.advance(values[f], boxes[f], wrapAxes[f]);
      }
    }
    return computeLagMeans(options.kernel,
                           values,
                           usedTimeSteps,
                           options.numVectors,
                           options.nrOfOrigins,
                           options.maxTau);
  }

  /** Find the rows of the atoms of each pair, see `resolveIdLists` */
  void resolvePairs(const pylimer_tools::utils::DumpFrameSoA& frame,
                    const size_t frameIdx,
                    const std::vector<long int>& atomIdsFrom,
                    const std::vector<long int>& atomIdsTo,
                    FrameScratch& scratch)
  {
    validateDumpFrameColumns(frame, frameIdx, true);
    resolveIdLists(frame.ids, atomIdsFrom, atomIdsTo, scratch);
  }

  Eigen::Vector3d pairVector(const pylimer_tools::utils::DumpFrameSoA& frame,
                             const FrameScratch& scratch,
                             const size_t pairIdx)
  {
    return unwrappedCoordFromSoA(frame, scratch.rowsB[pairIdx]) -
           unwrappedCoordFromSoA(frame, scratch.rowsA[pairIdx]);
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

  this->initialAngles.clear();
  const std::vector<long int>& angleFrom = this->dataFileParser.getAngleFrom();
  const std::vector<long int>& angleVia = this->dataFileParser.getAngleVia();
  const std::vector<long int>& angleTo = this->dataFileParser.getAngleTo();
  const std::vector<int>& angleTypes = this->dataFileParser.getAngleTypes();
  if (!angleFrom.empty() && angleVia.size() == angleFrom.size() &&
      angleTo.size() == angleFrom.size() &&
      angleTypes.size() == angleFrom.size()) {
    this->initialAngles.from.assign(angleFrom.begin(), angleFrom.end());
    this->initialAngles.via.assign(angleVia.begin(), angleVia.end());
    this->initialAngles.to.assign(angleTo.begin(), angleTo.end());
    this->initialAngles.type.assign(angleTypes.begin(), angleTypes.end());
  }

  this->initialDihedrals.clear();
  const std::vector<long int>& dihFrom =
    this->dataFileParser.getDihedralAngleFrom();
  const std::vector<long int>& dihVia1 =
    this->dataFileParser.getDihedralAngleVia1();
  const std::vector<long int>& dihVia2 =
    this->dataFileParser.getDihedralAngleVia2();
  const std::vector<long int>& dihTo =
    this->dataFileParser.getDihedralAngleTo();
  const std::vector<int>& dihTypes =
    this->dataFileParser.getDihedralAngleTypes();
  if (!dihFrom.empty() && dihVia1.size() == dihFrom.size() &&
      dihVia2.size() == dihFrom.size() && dihTo.size() == dihFrom.size() &&
      dihTypes.size() == dihFrom.size()) {
    this->initialDihedrals.from.assign(dihFrom.begin(), dihFrom.end());
    this->initialDihedrals.via1.assign(dihVia1.begin(), dihVia1.end());
    this->initialDihedrals.via2.assign(dihVia2.begin(), dihVia2.end());
    this->initialDihedrals.to.assign(dihTo.begin(), dihTo.end());
    this->initialDihedrals.type.assign(dihTypes.begin(), dihTypes.end());
  }
}

void
UniverseSequence::initializeFromDumpFile(
  const std::string& initialStructureDataFile,
  const std::string& dumpFile)
{
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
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
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
  this->modeDataFiles = true;
  this->reset();
  this->dataFiles = newDataFiles;
  this->length = newDataFiles.size();
  this->universeCache.reserve(this->length);
}

Universe
UniverseSequence::next()
{
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
  return this->atIndex(this->index++);
}

Universe
UniverseSequence::atIndex(size_t idx)
{
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
  INVALIDARG_EXP_IFN(idx < this->length,
                     "Index (" + std::to_string(idx) +
                       ") larger than nr. of universes (" +
                       std::to_string(this->length) + ").");
  if (!this->universeCache.contains(idx)) {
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
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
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
UniverseSequence::readValidatedTimesteps(
  size_t& startingIndexOut,
  const TimestepResetPolicy timestepResetPolicy)
{
  std::vector<long int> timeSteps = this->dumpFileParser.readTimeSteps();
  RUNTIME_EXP_IFN(
    timeSteps.size() >= this->getLength(),
    "Dump file seems inconsistent: read " + std::to_string(timeSteps.size()) +
      " time-steps, but expected " + std::to_string(this->getLength()) + ".");

  timeSteps.resize(this->getLength());

  startingIndexOut = 0;
  for (size_t i = 1; i < timeSteps.size(); ++i) {
    if (timeSteps[i] < timeSteps[i - 1]) {
      if (timestepResetPolicy == TimestepResetPolicy::THROW) {
        throw std::runtime_error(
          "Timestep decreased at frame " + std::to_string(i) + " (from " +
          std::to_string(timeSteps[i - 1]) + " to " +
          std::to_string(timeSteps[i]) + ") in '" +
          this->dumpFileParser.getFilePath() +
          "'. Slice the trajectory or pass "
          "TimestepResetPolicy.USE_AFTER_LAST_RESET to use only frames after "
          "the last reset.");
      }
      startingIndexOut = i;
    }
  }
  return timeSteps;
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
        pylimer_tools::utils::ReadableDumpFileSections::ATOM |
        pylimer_tools::utils::ReadableDumpFileSections::EXTRA_ATOM_ONLY,
      fallbackBox);

  if (!frame.hasTimestep) {
    throw std::runtime_error(
      "Universe with index " + std::to_string(universeIndex) +
      " does not have enough data on its timestep. Is the file defect?");
  }

  validateDumpFrameColumns(frame, universeIndex, true);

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
  const bool hasAtomTypes = frame.hasAtomTypeColumn;

  if (!hasAtomTypes && this->dataFileAtomIdToType.empty()) {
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
  atoms.ids = std::move(frame.ids);

  if (!frame.extraProps.empty()) {
    atoms.extraProps.reserve(frame.extraProps.size());
    for (std::pair<const std::string, std::vector<double>>& entry :
         frame.extraProps) {
      atoms.extraProps.emplace(entry.first, std::move(entry.second));
    }
  }

  if (hasAtomTypes) {
    atoms.types = std::move(frame.types);
  } else {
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
    state->angles = this->initialAngles;
    state->dihedrals = this->initialDihedrals;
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

    const size_t nAngles = this->initialAngles.size();
    for (size_t a = 0; a < nAngles; ++a) {
      if (atoms.containsId(this->initialAngles.from[a]) &&
          atoms.containsId(this->initialAngles.via[a]) &&
          atoms.containsId(this->initialAngles.to[a])) {
        state->angles.from.push_back(this->initialAngles.from[a]);
        state->angles.via.push_back(this->initialAngles.via[a]);
        state->angles.to.push_back(this->initialAngles.to[a]);
        state->angles.type.push_back(this->initialAngles.type[a]);
      }
    }

    const size_t nDihedrals = this->initialDihedrals.size();
    for (size_t d = 0; d < nDihedrals; ++d) {
      if (atoms.containsId(this->initialDihedrals.from[d]) &&
          atoms.containsId(this->initialDihedrals.via1[d]) &&
          atoms.containsId(this->initialDihedrals.via2[d]) &&
          atoms.containsId(this->initialDihedrals.to[d])) {
        state->dihedrals.from.push_back(this->initialDihedrals.from[d]);
        state->dihedrals.via1.push_back(this->initialDihedrals.via1[d]);
        state->dihedrals.via2.push_back(this->initialDihedrals.via2[d]);
        state->dihedrals.to.push_back(this->initialDihedrals.to[d]);
        state->dihedrals.type.push_back(this->initialDihedrals.type[d]);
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
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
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
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
  if (!this->modeDataFiles) {
    this->dumpFileParser.forgetAt(idx);
  }
  this->universeCache.erase(idx);
}

std::vector<double>
UniverseSequence::computeDistanceFromToAtoms(
  const std::vector<long int>& atomIdsFrom,
  const std::vector<long int>& atomIdsTo,
  const bool reduceMemory)
{
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
  if (this->modeDataFiles) {
    throw std::runtime_error("Datafiles R_ee not implemented yet.");
  }

  INVALIDARG_EXP_IFN(atomIdsFrom.size() == atomIdsTo.size(),
                     "Same size from and to is required.");

  const std::optional<Box> fallbackBox = this->makeFallbackBox();
  const size_t numFrames = this->getLength();
  const size_t pairsPerFrame = atomIdsTo.size();
  std::vector<double> results(numFrames * pairsPerFrame);
  if (numFrames == 0 || pairsPerFrame == 0) {
    return results;
  }

  constexpr pylimer_tools::utils::ReadableDumpFileSections frameSections =
    pylimer_tools::utils::ReadableDumpFileSections::BOX |
    pylimer_tools::utils::ReadableDumpFileSections::ATOM;

  forEachDumpFrame(this->dumpFileParser,
                   0,
                   numFrames,
                   frameSections,
                   fallbackBox,
                   !reduceMemory,
                   [&](const size_t f,
                       const pylimer_tools::utils::DumpFrameSoA& frame,
                       FrameScratch& scratch) {
                     resolvePairs(frame, f, atomIdsFrom, atomIdsTo, scratch);
                     for (size_t j = 0; j < pairsPerFrame; ++j) {
                       results[f * pairsPerFrame + j] =
                         pairVector(frame, scratch, j).norm();
                     }
                   });

  return results;
}

std::vector<Eigen::Vector3d>
UniverseSequence::computeVectorFromToAtoms(
  const std::vector<long int>& atomIdsFrom,
  const std::vector<long int>& atomIdsTo,
  const bool reduceMemory)
{
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
  if (this->modeDataFiles) {
    throw std::runtime_error("Datafiles R_ee not implemented yet.");
  }

  INVALIDARG_EXP_IFN(atomIdsFrom.size() == atomIdsTo.size(),
                     "Same size from and to is required.");

  const std::optional<Box> fallbackBox = this->makeFallbackBox();
  const size_t numFrames = this->getLength();
  const size_t pairsPerFrame = atomIdsTo.size();
  std::vector<Eigen::Vector3d> results(numFrames * pairsPerFrame);
  if (numFrames == 0 || pairsPerFrame == 0) {
    return results;
  }

  constexpr pylimer_tools::utils::ReadableDumpFileSections frameSections =
    pylimer_tools::utils::ReadableDumpFileSections::BOX |
    pylimer_tools::utils::ReadableDumpFileSections::ATOM;

  forEachDumpFrame(this->dumpFileParser,
                   0,
                   numFrames,
                   frameSections,
                   fallbackBox,
                   !reduceMemory,
                   [&](const size_t f,
                       const pylimer_tools::utils::DumpFrameSoA& frame,
                       FrameScratch& scratch) {
                     resolvePairs(frame, f, atomIdsFrom, atomIdsTo, scratch);
                     for (size_t j = 0; j < pairsPerFrame; ++j) {
                       results[f * pairsPerFrame + j] =
                         pairVector(frame, scratch, j);
                     }
                   });

  return results;
}

std::unordered_map<long int, double>
UniverseSequence::computeDistanceAutocorrelationFromToAtoms(
  const std::vector<long int>& atomIdsFrom,
  const std::vector<long int>& atomIdsTo,
  const int nrOfOrigins,
  const bool reduceMemory,
  const long int maxTau,
  const TimestepResetPolicy timestepResetPolicy)
{
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
  if (this->modeDataFiles) {
    throw std::runtime_error("Datafiles R_ee not implemented yet.");
  }

  INVALIDARG_EXP_IFN(atomIdsFrom.size() == atomIdsTo.size(),
                     "Same size from and to is required.");

  size_t startingIndex = 0;
  const std::vector<long int> timeSteps =
    this->readValidatedTimesteps(startingIndex, timestepResetPolicy);
  const size_t nPairs = atomIdsFrom.size();
  return computeDumpLagAverage(
    this->dumpFileParser,
    timeSteps,
    startingIndex,
    this->makeFallbackBox(),
    DumpLagAverageOptions{ .kernel = LagKernel::DOT_PRODUCT,
                           .numVectors = nPairs,
                           .nrOfOrigins = nrOfOrigins,
                           .reduceMemory = reduceMemory,
                           .maxTau = maxTau },
    [&](const pylimer_tools::utils::DumpFrameSoA& frame,
        const size_t frameIdx,
        FrameScratch& scratch) -> Eigen::VectorXd {
      resolvePairs(frame, frameIdx, atomIdsFrom, atomIdsTo, scratch);
      Eigen::VectorXd vectors(static_cast<Eigen::Index>(3 * nPairs));
      for (size_t j = 0; j < nPairs; ++j) {
        vectors.segment<3>(static_cast<Eigen::Index>(3 * j)) =
          pairVector(frame, scratch, j);
      }
      return vectors;
    },
    [](const pylimer_tools::utils::DumpFrameSoA&) -> std::array<bool, 3> {
      return { false, false, false };
    });
}

std::unordered_map<long int, double>
UniverseSequence::computeMsdForAtoms(
  const std::vector<long int>& atomIds,
  const int nrOfOrigins,
  const bool reduceMemory,
  const long int maxTau,
  const TimestepResetPolicy timestepResetPolicy)
{
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
  if (this->modeDataFiles) {
    return this->computeMsdForAtomsFromDataFiles(
      atomIds, nrOfOrigins, reduceMemory, maxTau);
  }
  return this->computeMsdForAtomsFromDumpFile(
    atomIds, nrOfOrigins, reduceMemory, maxTau, timestepResetPolicy);
}

std::unordered_map<long int, double>
UniverseSequence::computeMsdForAtomProperties(
  const std::vector<long int>& atomIds,
  const std::string& x,
  const std::string& y,
  const std::string& z,
  const int nrOfOrigins,
  const bool reduceMemory,
  const long int maxTau,
  const TimestepResetPolicy timestepResetPolicy)
{
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
  RUNTIME_EXP_IFN(!this->modeDataFiles,
                  "UniverseSequence::computeMsdForAtomProperties only "
                  "works with dump files.");

  size_t startingIndex = 0;
  const std::vector<long int> timeSteps =
    this->readValidatedTimesteps(startingIndex, timestepResetPolicy);
  const size_t numAtoms = atomIds.size();

  const PropCoordMeta metaX = classifyPropertyCoord(x, 0);
  const PropCoordMeta metaY = classifyPropertyCoord(y, 1);
  const PropCoordMeta metaZ = classifyPropertyCoord(z, 2);
  const bool anyScaled = metaX.isScaled || metaY.isScaled || metaZ.isScaled;
  const bool allScaled = metaX.isScaled && metaY.isScaled && metaZ.isScaled;
  const std::array<bool, 3> wrapAxes = { metaX.isWrappedPosition,
                                         metaY.isWrappedPosition,
                                         metaZ.isWrappedPosition };
  const auto extractPropertyCoords =
    [&](const pylimer_tools::utils::DumpFrameSoA& frame,
        const size_t frameIdx,
        FrameScratch& scratch) -> Eigen::VectorXd {
    validateDumpFrameColumns(frame, frameIdx, false);
    resolveIdLists(frame.ids, atomIds, {}, scratch);
    const std::vector<double>& propX = requireExtraProperty(frame, x, frameIdx);
    const std::vector<double>& propY = requireExtraProperty(frame, y, frameIdx);
    const std::vector<double>& propZ = requireExtraProperty(frame, z, frameIdx);

    const bool useTriclinicScaled =
      anyScaled && frame.hasBox && !frame.box.isOrthogonal();
    INVALIDARG_EXP_IFN(
      !useTriclinicScaled || allScaled,
      "Scaled atom coordinates in a triclinic box require all three axes "
      "(xs/ys/zs or xsu/ysu/zsu) to be scaled.");

    Eigen::VectorXd localCoords(static_cast<Eigen::Index>(3 * numAtoms));
    for (size_t j = 0; j < numAtoms; ++j) {
      const size_t row = scratch.rowsA[j];
      const Eigen::Index base = static_cast<Eigen::Index>(3 * j);
      if (useTriclinicScaled) {
        localCoords.segment<3>(base) = frame.box.fromFractional(
          Eigen::Vector3d(propX[row], propY[row], propZ[row]));
      } else {
        const double vx =
          metaX.isScaled
            ? (frame.box.getLowX() + propX[row] * frame.box.getLx())
            : propX[row];
        const double vy =
          metaY.isScaled
            ? (frame.box.getLowY() + propY[row] * frame.box.getLy())
            : propY[row];
        const double vz =
          metaZ.isScaled
            ? (frame.box.getLowZ() + propZ[row] * frame.box.getLz())
            : propZ[row];
        localCoords[base] = vx;
        localCoords[base + 1] = vy;
        localCoords[base + 2] = vz;
      }
    }
    return localCoords;
  };

  return computeDumpLagAverage(
    this->dumpFileParser,
    timeSteps,
    startingIndex,
    this->makeFallbackBox(),
    DumpLagAverageOptions{
      .numVectors = numAtoms,
      .nrOfOrigins = nrOfOrigins,
      .reduceMemory = reduceMemory,
      .maxTau = maxTau,
      .sections = pylimer_tools::utils::ReadableDumpFileSections::BOX |
                  pylimer_tools::utils::ReadableDumpFileSections::ATOM |
                  pylimer_tools::utils::ReadableDumpFileSections::EXTRA_ATOM },
    extractPropertyCoords,
    [&wrapAxes](const pylimer_tools::utils::DumpFrameSoA&) {
      return wrapAxes;
    });
}

std::unordered_map<long int, double>
UniverseSequence::computeMsdForAtomsFromDumpFile(
  const std::vector<long int>& atomIds,
  const int nrOfOrigins,
  const bool reduceMemory,
  const long int maxTau,
  const TimestepResetPolicy timestepResetPolicy)
{
  RUNTIME_EXP_IFN(!this->modeDataFiles,
                  "UniverseSequence::computeMsdForAtomsFromDumpFile only "
                  "works with dump files.");

  size_t startingIndex = 0;
  const std::vector<long int> timeSteps =
    this->readValidatedTimesteps(startingIndex, timestepResetPolicy);
  const size_t numAtoms = atomIds.size();
  return computeDumpLagAverage(
    this->dumpFileParser,
    timeSteps,
    startingIndex,
    this->makeFallbackBox(),
    DumpLagAverageOptions{ .numVectors = numAtoms,
                           .nrOfOrigins = nrOfOrigins,
                           .reduceMemory = reduceMemory,
                           .maxTau = maxTau },
    [&](const pylimer_tools::utils::DumpFrameSoA& frame,
        const size_t frameIdx,
        FrameScratch& scratch) -> Eigen::VectorXd {
      validateDumpFrameColumns(frame, frameIdx, true);
      resolveIdLists(frame.ids, atomIds, {}, scratch);
      Eigen::VectorXd coords(static_cast<Eigen::Index>(3 * numAtoms));
      for (size_t j = 0; j < numAtoms; ++j) {
        coords.segment<3>(static_cast<Eigen::Index>(3 * j)) =
          unwrappedCoordFromSoA(frame, scratch.rowsA[j]);
      }
      return coords;
    },
    temporalWrapAxes);
}

std::unordered_map<long int, double>
UniverseSequence::computeMsdForAtomsFromDataFiles(
  const std::vector<long int>& atomIds,
  const int nrOfOrigins,
  const bool reduceMemory,
  const long int maxTau)
{
  const size_t numFrames = this->getLength();
  const size_t numAtoms = atomIds.size();
  if (numFrames == 0 || numAtoms == 0) {
    return {};
  }

  std::optional<Box> box;
  std::vector<VertexIdx> vertexIds(numAtoms);
  const auto readCoordinates = [&](const size_t frameIdx) -> Eigen::VectorXd {
    const Universe universe = this->atIndex(frameIdx);
    if (!box.has_value()) {
      box = universe.getBox();
    }
    RUNTIME_EXP_IFN(universe.getBox() == *box,
                    "Boxes must be the same for all universes.");
    for (size_t i = 0; i < numAtoms; ++i) {
      vertexIds[i] = universe.getIdxByAtomId(static_cast<AtomId>(atomIds[i]));
    }
    return universe.getUnwrappedVertexCoordinates(vertexIds, *box);
  };

  // The timestep is not read from data files, so the frame index is the time
  if (reduceMemory) {
    StreamingLagCorrelator correlator(
      LagKernel::SQUARED_DISTANCE, numFrames, numAtoms, nrOfOrigins, maxTau);
    for (size_t f = 0; f < numFrames; ++f) {
      const Eigen::VectorXd coordinates = readCoordinates(f);
      this->forgetAtIndex(f);
      correlator.addFrame(static_cast<long int>(f), coordinates);
    }
    return correlator.finalize();
  }

  std::vector<Eigen::VectorXd> coordinates;
  coordinates.reserve(numFrames);
  for (size_t f = 0; f < numFrames; ++f) {
    coordinates.push_back(readCoordinates(f));
  }
  std::vector<long int> frameIndices(numFrames);
  std::iota(frameIndices.begin(), frameIndices.end(), 0L);
  return computeLagMeans(LagKernel::SQUARED_DISTANCE,
                         coordinates,
                         frameIndices,
                         numAtoms,
                         nrOfOrigins,
                         maxTau);
}

void
UniverseSequence::resetIterator()
{
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
  this->index = 0;
}

size_t
UniverseSequence::getLength() const
{
  const std::lock_guard<std::recursive_mutex> lock(this->mutex);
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
  this->initialAngles.clear();
  this->initialDihedrals.clear();
  this->length = 0;
  this->resetIterator();
}
} // namespace pylimer_tools::entities
