#include "./DPDSimulator.h"
#ifdef USE_METAL
#include "./MetalDPDBackend.h"
#endif
#include "../utils/ParallelExceptionGuard.h"
#include "../utils/PerformanceTimer.h"
#include "../utils/PeriodicGridUtils.h"
#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"

#include <exception>
#include <fstream>
#include <iostream>
#include <numbers>
#include <numeric>
#include <random>
#include <unordered_set>

namespace pylimer_tools::sim::dpd {

#ifndef USE_METAL
class MetalDPDBackend
{};
#endif

namespace {
  int computeNeighborBufferCap(const int numAtoms,
                               const double cutoff,
                               const double volume)
  {
    if (numAtoms <= 0) {
      return 64;
    }
    const double safeVol = volume > 0.0 ? volume : 1.0;
    const double cellVol =
      std::ceil((3.1 * cutoff) * (3.1 * cutoff) * (3.1 * cutoff));
    const double rawEst = static_cast<double>(numAtoms) * (cellVol / safeVol);
    const double maxCap = static_cast<double>(std::max(64, numAtoms));
    if (!std::isfinite(rawEst) || rawEst >= maxCap) {
      return std::max(64, numAtoms);
    }
    return std::max(64, static_cast<int>(rawEst));
  }

  /** The independent components of a symmetric 3x3 sum of outer products. */
  struct SymmetricSum
  {
    double xx = 0.0;
    double yy = 0.0;
    double zz = 0.0;
    double xy = 0.0;
    double xz = 0.0;
    double yz = 0.0;

    void add(const double scale, const Eigen::Vector3d& v)
    {
      xx += scale * v[0] * v[0];
      yy += scale * v[1] * v[1];
      zz += scale * v[2] * v[2];
      xy += scale * v[0] * v[1];
      xz += scale * v[0] * v[2];
      yz += scale * v[1] * v[2];
    }

    void add(const SymmetricSum& other)
    {
      xx += other.xx;
      yy += other.yy;
      zz += other.zz;
      xy += other.xy;
      xz += other.xz;
      yz += other.yz;
    }

    [[nodiscard]] Eigen::Matrix3d toMatrix() const
    {
      Eigen::Matrix3d m;
      m << xx, xy, xz, xy, yy, yz, xz, yz, zz;
      return m;
    }
  };

  /**
   * @brief Call @p perAtom(i, sum) for each atom in parallel, and return the
   * total of the sums.
   *
   * The atoms are summed in chunks of a fixed size, so that rounding does not
   * depend on the number of threads.
   */
  template<typename PerAtom>
  Eigen::Matrix3d sumOverAtoms(const size_t numAtoms,
                               const int numThreads,
                               const PerAtom& perAtom)
  {
    constexpr size_t chunkSize = 4096;
    const size_t numChunks = (numAtoms + chunkSize - 1) / chunkSize;
    std::vector<SymmetricSum> chunkSums(numChunks);
#pragma omp parallel for schedule(static) if (numChunks > 1 && numThreads > 1) \
  num_threads(numThreads)
    for (size_t chunk = 0; chunk < numChunks; ++chunk) {
      SymmetricSum sum;
      const size_t end = std::min(numAtoms, (chunk + 1) * chunkSize);
      for (size_t i = chunk * chunkSize; i < end; ++i) {
        perAtom(i, sum);
      }
      chunkSums[chunk] = sum;
    }
    SymmetricSum total;
    for (const SymmetricSum& sum : chunkSums) {
      total.add(sum);
    }
    return total.toMatrix();
  }

  /** Random numbers with zero mean and unit variance for the pair forces. */
  struct RandomForceSampler
  {
    RandomForceSampler(
      const std::uniform_real_distribution<double>& uniformDistribution,
      const RandomForceDistribution distribution)
      : uniform(uniformDistribution)
      , isGaussian(distribution == RandomForceDistribution::GAUSSIAN)
    {
    }

    double operator()(std::mt19937& rng)
    {
      return this->isGaussian ? this->gaussian(rng) : this->uniform(rng);
    }

  private:
    std::uniform_real_distribution<double> uniform;
    std::normal_distribution<double> gaussian{ 0.0, 1.0 };
    const bool isGaussian;
  };

#ifdef USE_METAL
  uint64_t hashSeedStringFnv1a(const std::string& seed)
  {
    uint64_t hash = 14695981039346656037ULL;
    for (const char c : seed) {
      hash ^= static_cast<uint64_t>(static_cast<unsigned char>(c));
      hash *= 1099511628211ULL;
    }
    return hash;
  }
#endif
} // namespace

MetalBackendHandle::MetalBackendHandle() = default;

MetalBackendHandle::~MetalBackendHandle() = default;

// a copy never shares GPU resources: it starts empty and is re-created (and
// re-uploaded) lazily from the copied host state on first use
MetalBackendHandle::MetalBackendHandle(const MetalBackendHandle&) noexcept {}

MetalBackendHandle&
MetalBackendHandle::operator=(const MetalBackendHandle& other) noexcept
{
  if (this != &other) {
    this->ptr.reset();
  }
  return *this;
}

MetalBackendHandle::MetalBackendHandle(MetalBackendHandle&&) noexcept = default;

MetalBackendHandle&
MetalBackendHandle::operator=(MetalBackendHandle&&) noexcept = default;

bool
DPDSimulator::isMetalAvailable()
{
#ifdef USE_METAL
  return isMetalDPDAvailable();
#else
  return false;
#endif
}

void
DPDSimulator::configBackend(const DPDBackend newBackend)
{
  if (newBackend == DPDBackend::METAL && !DPDSimulator::isMetalAvailable()) {
    throw std::runtime_error(
      "Metal DPD backend requested, but Metal GPU acceleration is not "
      "available on this system.");
  }
  requireBackendSupport(
    newBackend, this->integrator, this->randomForceDistribution);
  this->backend = newBackend;
}

DPDBackend
DPDSimulator::getEffectiveBackend() const
{
  if (this->backend == DPDBackend::AUTO) {
    // check the size first: probing Metal compiles all shader pipelines
    return (this->numAtoms >= kMetalAutoMinAtoms &&
            metalSupports(this->integrator, this->randomForceDistribution) &&
            DPDSimulator::isMetalAvailable())
             ? DPDBackend::METAL
             : DPDBackend::CPU;
  }
  if (this->backend == DPDBackend::METAL && DPDSimulator::isMetalAvailable()) {
    return DPDBackend::METAL;
  }
  return DPDBackend::CPU;
}

void
DPDSimulator::resetMetalProfileTimings()
{
#ifdef USE_METAL
  if (this->metalBackend) {
    this->metalBackend->resetProfileTimings();
  }
#endif
}

double
DPDSimulator::getMetalGpuKernelMs() const
{
#ifdef USE_METAL
  if (this->metalBackend) {
    return this->metalBackend->getProfileTimings().gpuKernelMs;
  }
#endif
  return 0.0;
}

double
DPDSimulator::getMetalHostSyncMs() const
{
#ifdef USE_METAL
  if (this->metalBackend) {
    return this->metalBackend->getProfileTimings().hostSyncMs;
  }
#endif
  return 0.0;
}

void
DPDSimulator::resetMetalBackendOnLoad()
{
  this->metalBackend.ptr.reset();
  this->metalStateDirty = true;
  this->markMetalTopologyDirty();
  this->metalHasAuthoritativeState = false;
}

#ifdef USE_METAL
MetalDPDForceParams
DPDSimulator::metalForceParams(const double timeStep, const double cutoff) const
{
  MetalDPDForceParams params;
  params.A = this->A;
  params.gamma = this->gamma;
  params.sigma = this->sigma;
  params.k = this->k;
  params.dt = timeStep;
  params.lambda = this->lambda;
  params.cutoff = cutoff;
  params.bondRestLength = this->bondRestLength;
  params.conservativeVirialOnly =
    this->pairVirialContribution == PairVirialContribution::CONSERVATIVE_ONLY;
  params.assumeBoxLargeEnough = this->assumeBoxLargeEnough;
  return params;
}
#endif

void
DPDSimulator::ensureMetalBackendCreated()
{
#ifdef USE_METAL
  if (!this->metalBackend) {
    this->metalBackend.ptr = std::make_unique<MetalDPDBackend>();
    this->metalBackend->seed(hashSeedStringFnv1a(this->currentSeedString),
                             this->metalStepCounter);
    this->metalStateDirty = true;
    this->markMetalTopologyDirty();
    this->metalPairTableDirty = true;
  }
#endif
}

void
DPDSimulator::uploadMetalTopologyIfDirty()
{
#ifdef USE_METAL
  if (this->metalCovalentTopologyDirty) {
    this->metalBackend->uploadCovalentTopology(this->numAtoms,
                                               this->numBonds,
                                               this->bondPartnersA,
                                               this->bondPartnersB,
                                               this->bondBoxOffsets,
                                               this->box);
    this->metalCovalentTopologyDirty = false;
  }
  if (this->metalSlipSpringTopologyDirty) {
    this->metalBackend->uploadSlipSprings(this->numAtoms,
                                          this->numBonds,
                                          this->numSlipSprings,
                                          this->bondPartnersA,
                                          this->bondPartnersB,
                                          this->bondBoxOffsets,
                                          this->slipSpringActive,
                                          this->box);
    this->metalSlipSpringTopologyDirty = false;
  }
  if (this->metalPairTableDirty) {
    this->metalBackend->uploadPairRepulsion(this->compactAtomTypeIdx,
                                            this->pairATable);
    this->metalPairTableDirty = false;
  }
#endif
}

void
DPDSimulator::ensureMetalBackendReady()
{
#ifdef USE_METAL
  this->ensureMetalBackendCreated();
  if (this->metalStateDirty) {
    this->metalBackend->uploadState(this->coordinates,
                                    this->currentVelocities,
                                    this->currentVelocitiesPlus,
                                    this->currentForces,
                                    this->box);
    this->metalStateDirty = false;
  }
  this->uploadMetalTopologyIfDirty();
#endif
}

void
DPDSimulator::syncCoordinatesFromMetalToCpu()
{
#ifdef USE_METAL
  if (!this->metalHasAuthoritativeState || !this->metalBackend) {
    return;
  }
  this->metalBackend->downloadCoordinatesOnly(this->coordinates, this->box);
  this->verletValid = false;
  this->neighbourlistDirty = true;
#endif
}

void
DPDSimulator::syncStateFromMetalToCpu()
{
#ifdef USE_METAL
  if (!this->metalHasAuthoritativeState || !this->metalBackend) {
    return;
  }
  this->syncCoordinatesFromMetalToCpu();
  this->metalBackend->downloadVelocitiesAndForces(
    this->currentVelocities, this->currentVelocitiesPlus, this->currentForces);
  this->metalStepCounter = this->metalBackend->getStepCounter();
  this->metalHasAuthoritativeState = false;
#endif
}

void
DPDSimulator::syncMetalForOutput(const long int outputStep)
{
#ifdef USE_METAL
  if (this->needsFullStateAtStep(outputStep)) {
    this->syncStateFromMetalToCpu();
  } else if (this->needsCoordinatesAtStep(outputStep)) {
    this->syncCoordinatesFromMetalToCpu();
  }
#endif
}

DPDSimulator::DPDSimulator(const pylimer_tools::entities::Universe& u,
                           const int crossLinkerType,
                           const int slipspringBondType,
                           const bool is2D,
                           const std::string& seed,
                           const bool assumeBoxLargeEnough)
  : box(u.getBox())
{
  INVALIDARG_EXP_IFN(!is2D, "2D simulations are not supported yet.");
  this->is2D = is2D;
  this->assumeBoxLargeEnough = assumeBoxLargeEnough;
  this->reseedRandomness(seed);
  const double mean = 0.0;
  const double std = 1.0;
  const double a = mean - std::numbers::sqrt3 * std;
  const double b = mean + std::numbers::sqrt3 * std;
  this->uniform_rand_mean0std1 = std::uniform_real_distribution<double>(a, b);
  this->uniform_rand_between_0_1 =
    std::uniform_real_distribution<double>(0., 1.);

  // initialize the faster data structure
  this->box = u.getBox();
  this->coordinates = u.getUnwrappedVertexCoordinates(this->box);
  const pylimer_tools::entities::EdgeList edges = u.getEdges();
  INVALIDARG_EXP_IFN(
    this->coordinates.size() / 3 <= std::numeric_limits<int>::max() &&
      edges.from.size() <=
        static_cast<size_t>(std::numeric_limits<int>::max() / 2),
    "The universe has too many atoms or bonds for the DPDSimulator.");
  this->bondPartnersA =
    Eigen::ArrayXi::Zero(static_cast<Eigen::Index>(edges.from.size()));
  this->bondPartnersB =
    Eigen::ArrayXi::Zero(static_cast<Eigen::Index>(edges.to.size()));
  this->bondTypes =
    Eigen::ArrayXi::Zero(static_cast<Eigen::Index>(edges.type.size()));

  this->numBonds = 0;
  this->numSlipSprings = 0;
  // we have to "sort" the edges such that the slip-springs are at the end
  // so, first add "normal" bonds
  for (size_t i = 0; i < edges.from.size(); i++) {
    if (edges.type[i] != slipspringBondType) {
      this->bondPartnersA(this->numBonds) = static_cast<int>(edges.from[i]);
      this->bondPartnersB(this->numBonds) = static_cast<int>(edges.to[i]);
      this->bondTypes(this->numBonds) = static_cast<int>(edges.type[i]);
      this->numBonds += 1;
    }
  }
  // then, iterate again to add slip-springs
  for (size_t i = 0; i < edges.from.size(); i++) {
    if (edges.type[i] == slipspringBondType) {
      this->bondPartnersA(this->numBonds + this->numSlipSprings) =
        static_cast<int>(edges.from[i]);
      this->bondPartnersB(this->numBonds + this->numSlipSprings) =
        static_cast<int>(edges.to[i]);
      this->bondTypes(this->numBonds + this->numSlipSprings) =
        static_cast<int>(edges.type[i]);
      this->numSlipSprings += 1;
    }
  }

  this->numInitialBonds = this->numBonds;

  this->neighbourlist.initialize(this->coordinates, this->box, 1.0);
  this->numAtoms = static_cast<int>(this->coordinates.size() / 3);
  this->idxFunctionalities = Eigen::ArrayXi::Zero(this->numAtoms);
  this->atomTypes = u.getPropertyValues<int>("type");
  const std::vector<pylimer_tools::entities::AtomId> rawAtomIds =
    u.getPropertyValues<pylimer_tools::entities::AtomId>("id");
  this->atomIds.assign(rawAtomIds.begin(), rawAtomIds.end());
  this->crossLinkerType = crossLinkerType;
  this->slipspringBondType = slipspringBondType;

  this->rebuildBondAdjacency();
  for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(this->numAtoms); ++i) {
    // idxFunctionalities counts covalent bonds only (slip-springs are stored
    // separately in the intrusive half-edge list)
    this->idxFunctionalities[i] =
      static_cast<int>(this->covalentBondsOf(static_cast<size_t>(i)).size());
  }
  this->rebuildRelocationTargets();
  this->computeInitialMoleculeIdx();
  this->rebuildPairATable();

  this->resetBondOffsets();
  this->resetSlipSpringActivity();

  // simulation state
  this->currentVelocitiesPlus = Eigen::VectorXd::Zero(coordinates.size());
  this->currentVelocities = Eigen::VectorXd::Zero(coordinates.size());
  if (u.vertexPropertyExists("vx") && u.vertexPropertyExists("vy") &&
      u.vertexPropertyExists("vz")) {
    const std::vector<double> vx = u.getPropertyValues<double>("vx");
    const std::vector<double> vy = u.getPropertyValues<double>("vy");
    const std::vector<double> vz = u.getPropertyValues<double>("vz");
    for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
      const Eigen::Index coordBase = static_cast<Eigen::Index>(i * 3);
      this->currentVelocities(coordBase) = vx[i];
      this->currentVelocities(coordBase + 1) = vy[i];
      this->currentVelocities(coordBase + 2) = vz[i];
    }
  }

  this->currentForces = Eigen::VectorXd::Zero(coordinates.size());
  this->currentStressTensor = Eigen::Matrix3d::Zero();
  // with zero velocity, we don't have kinetic contributions
  // we want to compute forces such that the initial pressure etc. is
  // correct
  this->refreshCurrentState();
}

/**
 * @brief Run the main simulation loop with DPD and optionally Monte Carlo steps
 *
 * @param nSteps Number of simulation steps to run
 * @param withMC Whether to include Monte Carlo moves during simulation
 * @param shouldInterrupt Function to check if simulation should be interrupted
 * @param cleanupInterrupt Function to call when cleaning up after interruption
 */
void
DPDSimulator::runSimulation(const long int nSteps,
                            const bool withMC,
                            const std::function<bool()>& shouldInterrupt,
                            const std::function<void()>& cleanupInterrupt)
{
  INVALIDARG_EXP_IFN(nSteps >= 0,
                     "Number of simulation steps must be non-negative.");

  if (nSteps > 0 && this->forcesDirty) {
    this->refreshCurrentState();
  }

  const bool useMetal =
    (this->getEffectiveBackend() == DPDBackend::METAL && this->numAtoms > 0);
  if (!useMetal) {
    this->metalStateDirty = true;
    this->markMetalTopologyDirty();
  }

  bool wasInterrupted = false;
  const double halfDt = 0.5 * this->dt;
  // DPD-VV corrects the friction after the step instead of extrapolating
  const double lambdaDt = this->integrator == DPDIntegrator::DPD_VV
                            ? halfDt
                            : this->lambda * this->dt;

  DPDPerformanceTimer timer;
  timer.registerSections(DPDPerformanceSectionNames);

  const pylimer_tools::entities::Box originalBox = this->box;

  // Leave the current state on the CPU also if e.g. an output throws. The
  // regular path synchronizes explicitly below, such that errors propagate.
  struct MetalSyncGuard
  {
    DPDSimulator& sim;
    ~MetalSyncGuard()
    {
      try {
        this->sim.syncStateFromMetalToCpu();
      } catch (const std::exception& e) {
        std::cerr << "WARNING: failed to retrieve the state from the GPU: "
                  << e.what() << std::endl;
      }
    }
  };
  const MetalSyncGuard metalSyncGuard{ *this };

  {
    ScopedOutputSession outputSession(*this);

    // start iterating over the steps to take; MC and bond formation follow
    // the global step, so that chunked runs keep their configured cadence
    long int step = 0;
    while (step < nSteps) {
      const long int globalStep = this->currentStep;
      if (withMC && ((globalStep % this->nStepsDPD) == 0)) {
        this->runMCPhase(timer);
      }

      const int batchLen =
        useMetal ? static_cast<int>(
                     this->computeNextMetalBatchLen(step, nSteps, withMC))
                 : 1;

      if (useMetal) {
        this->advanceMetalBatch(step, batchLen, nSteps, originalBox, timer);
      } else {
        this->advanceCpuStep(
          step, nSteps, originalBox, halfDt, lambdaDt, timer);
      }

      this->currentStep += batchLen;
      this->currentTime += static_cast<double>(batchLen) * this->dt;

      // bond formation
      if (this->bondsToForm > 0 && ((globalStep % this->formBondsEvery) == 0)) {
        assert(batchLen == 1);
        timer.section(sectionIdx(DPDPerformanceSections::MODIFY));
        if (useMetal) {
          this->syncStateFromMetalToCpu();
        }
        // addEdges() marks the Metal topology dirty if bonds were formed
        this->attemptBondFormation();
      }

      // output
      if (this->needsOutputAtStep(this->currentStep)) {
        timer.section(sectionIdx(DPDPerformanceSections::OUTPUT));
        if (useMetal) {
          this->syncMetalForOutput(this->currentStep);
        }
        this->handleOutput(this->currentStep);
      }

      step += batchLen;

      // allow Ctrl+C etc., without locking too much
      if (shouldInterrupt()) {
        wasInterrupted = true;
        break;
      }
    }
  }

  if (useMetal) {
    this->syncStateFromMetalToCpu();
  }

  this->finishSimulationRun(nSteps, wasInterrupted, cleanupInterrupt, timer);
}

void
DPDSimulator::runMCPhase(DPDPerformanceTimer& timer)
{
  this->numShifts = 0;
  this->numRelocations = 0;
  const bool grandCanonical =
    this->slipSpringEnsemble == SlipSpringEnsemble::GRAND_CANONICAL;
  if (this->numSlipSprings == 0 && !grandCanonical) {
    return;
  }
  timer.section(sectionIdx(DPDPerformanceSections::RELOCATION));
  // MC only reads coordinates and only changes slip-spring topology, so a GPU
  // keeps the authoritative particle state, unless the velocities are needed to
  // determine the temperature
  if (this->hasThermostat()) {
    this->syncCoordinatesFromMetalToCpu();
  } else {
    this->syncStateFromMetalToCpu();
  }
  // the MC moves sample the canonical ensemble at the thermostat temperature,
  // not at the fluctuating instantaneous kinetic temperature
  const double mcKbT = this->getTargetKbT();
  this->changeBonds(BondRange::SLIP_SPRINGS, [&]() {
    if (grandCanonical) {
      const SlipSpringKineticsCounts counts =
        this->runSlipSpringKineticsImpl(this->nStepsMC, mcKbT);
      this->numShifts = counts.hops;
      this->numRelocations = counts.created;
      return;
    }
    this->numRelocations = this->relocateSlipSpringsImpl(mcKbT);
    timer.section(sectionIdx(DPDPerformanceSections::SHIFT));
    for (long int i = 0; i < this->nStepsMC; ++i) {
      this->numShifts += this->shiftSlipSpringsImpl(mcKbT);
    }
  });
}

void
DPDSimulator::finishSimulationRun(const long int nSteps,
                                  const bool wasInterrupted,
                                  const std::function<void()>& cleanupInterrupt,
                                  DPDPerformanceTimer& timer)
{
  if (this->doDeformation && !wasInterrupted) {
    // When nSteps > 0, step (nSteps - 1) already deformed to f = 1.0 and
    // evaluated end-of-step forces; only refresh state when nSteps == 0 so
    // Velocity-Verlet continuity and RNG state are preserved.
    this->deformBoxImmediatelyImpl(this->deformationTargetBox, nSteps <= 0);
    this->doDeformation = false;
  }
  this->ensureNeighbourListCurrent();

  timer.stop();
  if (this->printTimings) {
    timer.output();
  }

  if (wasInterrupted) {
    cleanupInterrupt();
  }
}

long int
DPDSimulator::computeNextMetalBatchLen(const long int step,
                                       const long int nSteps,
                                       const bool withMC) const
{
  const long int adaptiveCap = std::clamp<long int>(
    2000000L / std::max<long int>(1L, static_cast<long int>(this->numAtoms)),
    128L,
    512L);
  long int maxBatch = std::min<long int>(adaptiveCap, nSteps - step);
  // stop each batch before the next MC phase or bond formation is due
  const auto stepsToNextMultiple = [this](const long int every) {
    return every - (this->currentStep % every);
  };
  if (withMC) {
    maxBatch = std::min(maxBatch, stepsToNextMultiple(this->nStepsDPD));
  }
  if (this->bondsToForm > 0) {
    maxBatch =
      (this->currentStep % this->formBondsEvery) == 0
        ? 1
        : std::min(maxBatch, stepsToNextMultiple(this->formBondsEvery));
  }
  if (this->hasOutputsOrRestart()) {
    for (long int kStep = 1; kStep <= maxBatch; ++kStep) {
      if (this->needsOutputAtStep(this->currentStep + kStep)) {
        maxBatch = kStep;
        break;
      }
    }
  }
  return maxBatch;
}

void
DPDSimulator::advanceCpuStep(const long int step,
                             const long int nSteps,
                             const pylimer_tools::entities::Box& originalBox,
                             const double halfDt,
                             const double lambdaDt,
                             DPDPerformanceTimer& timer)
{
  // update coordinates & velocities
  timer.section(sectionIdx(DPDPerformanceSections::TIME_STEPPING));
  this->currentVelocitiesPlus =
    this->currentVelocities + halfDt * this->currentForces;
  this->coordinates += this->dt * this->currentVelocitiesPlus;
  this->neighbourlistDirty = true;
  this->currentVelocities += lambdaDt * this->currentForces;

  // deformation
  if (this->doDeformation) {
    // adjust box
    const pylimer_tools::entities::Box nextBox = originalBox.interpolate(
      this->deformationTargetBox,
      (1. + static_cast<double>(step)) / static_cast<double>(nSteps));
    this->deformBoxImmediatelyImpl(nextBox, false);
  }

  // re-compute the forces with these updated coordinates & velocities
  timer.section(sectionIdx(DPDPerformanceSections::FORCES));
  this->forcesDirty = true; // in case of an exception
  computeForces(this->currentForces,
                this->currentStressTensor,
                this->coordinates,
                this->currentVelocities,
                timer,
                this->dt,
                1.0);

  // correct the velocities
  timer.section(sectionIdx(DPDPerformanceSections::TIME_STEPPING));
  this->currentVelocities =
    this->currentVelocitiesPlus + halfDt * this->currentForces;

  if (this->integrator == DPDIntegrator::DPD_VV && this->gamma > 0.0) {
    // the friction is linear in the velocities, so that only the one due to the
    // last half-kick has to be added
    timer.section(sectionIdx(DPDPerformanceSections::PAIR_FORCE));
    Eigen::Matrix3d frictionVirial = Eigen::Matrix3d::Zero();
    this->accumulatePairForces<true>(this->currentForces,
                                     frictionVirial,
                                     this->currentForces,
                                     this->dt,
                                     1.0,
                                     halfDt);
    this->currentStressTensor += frictionVirial / this->box.getVolume();
    timer.section(sectionIdx(DPDPerformanceSections::TIME_STEPPING));
  }
  this->forcesDirty = false;

  // kinetic term of the stress/pressure
  this->currentStressTensor +=
    this->computeKineticVirial() / this->box.getVolume();
}

void
DPDSimulator::advanceMetalBatch(const long int step,
                                const int batchLen,
                                const long int nSteps,
                                const pylimer_tools::entities::Box& originalBox,
                                DPDPerformanceTimer& timer)
{
#ifdef USE_METAL
  this->ensureMetalBackendReady();
  // from here on, the GPU state is ahead of the one on the CPU, even if one of
  // the submitted command buffers fails
  this->metalHasAuthoritativeState = true;
  this->forcesDirty = true;

  const bool needStressOrTemp =
    this->needsOutputAtStep(this->currentStep + batchLen) ||
    (step + batchLen == nSteps);

  const MetalDPDForceParams params = this->metalForceParams(this->dt, 1.0);

  timer.section(sectionIdx(DPDPerformanceSections::TIME_STEPPING));
  MetalDPDStepResult res;
  if (this->doDeformation) {
    res = this->metalBackend->runDeformingSteps(batchLen,
                                                step,
                                                nSteps,
                                                originalBox,
                                                this->deformationTargetBox,
                                                params,
                                                needStressOrTemp);
    const pylimer_tools::entities::Box prevBox = this->box;
    this->box = originalBox.interpolate(this->deformationTargetBox,
                                        static_cast<double>(step + batchLen) /
                                          static_cast<double>(nSteps));
    prevBox.adjustVectorsTo(this->bondBoxOffsets, this->box);
  } else {
    res =
      this->metalBackend->runBatchedSteps(batchLen, params, needStressOrTemp);
  }

  this->metalStepCounter = this->metalBackend->getStepCounter();
  this->forcesDirty = false;
  if (needStressOrTemp) {
    this->currentStressTensor = res.stressTensor;
    this->lastMetalTemperature = res.temperature;
  }
#else
  (void)step;
  (void)batchLen;
  (void)nSteps;
  (void)originalBox;
  (void)timer;
  throw std::runtime_error(
    "Metal DPD backend requested, but Metal support is not compiled in.");
#endif
}

/**
 * @brief re-calculate forces, stress tensor & pressure
 *
 */
void
DPDSimulator::refreshCurrentState()
{
  this->forcesDirty = true; // in case of an exception
  pylimer_tools::utils::PerformanceTimer timer =
    pylimer_tools::utils::PerformanceTimer<static_cast<size_t>(
      DPDPerformanceSections::NUM_PERFORMANCE_SECTIONS)>();
  computeForces(this->currentForces,
                this->currentStressTensor,
                this->coordinates,
                this->currentVelocities,
                timer,
                this->dt,
                1.0);
  this->forcesDirty = false;
  // kinetic term of the stress/pressure
  this->currentStressTensor +=
    this->computeKineticVirial() / this->box.getVolume();
}

/**
 * @brief Set a new seed for the random generator
 *
 * @param seed
 */
void
DPDSimulator::reseedRandomness(const std::string& seed)
{
  if (seed.empty()) {
    std::random_device rd;
    this->currentSeedString = "random_" + std::to_string(rd()) + "_" +
                              std::to_string(rd()) + "_" +
                              std::to_string(rd()) + "_" + std::to_string(rd());
  } else {
    this->currentSeedString = seed;
  }
  std::seed_seq seed2(this->currentSeedString.begin(),
                      this->currentSeedString.end());
  this->e2 = std::mt19937(seed2);
  this->initThreadRNGs();
  this->metalStepCounter = 0;
#ifdef USE_METAL
  if (this->metalBackend) {
    this->metalBackend->seed(hashSeedStringFnv1a(this->currentSeedString), 0);
  }
#endif
}

void
DPDSimulator::resetSlipSpringActivity()
{
  this->slipSpringActive.assign(static_cast<size_t>(this->numSlipSprings), 1);
  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    this->resetSlipSpringActivity(i);
  }
}

void
DPDSimulator::rebuildCovalentCSR()
{
  const size_t nAtomsU = static_cast<size_t>(this->numAtoms);
  const size_t nCovU = static_cast<size_t>(this->numBonds);
  this->covalentBondOffsets.assign(nAtomsU + 1, 0);
  for (size_t b = 0; b < nCovU; ++b) {
    const Eigen::Index bEigen = static_cast<Eigen::Index>(b);
    this->covalentBondOffsets[static_cast<size_t>(this->bondPartnersA[bEigen]) +
                              1] += 1;
    this->covalentBondOffsets[static_cast<size_t>(this->bondPartnersB[bEigen]) +
                              1] += 1;
  }
  std::partial_sum(this->covalentBondOffsets.begin(),
                   this->covalentBondOffsets.end(),
                   this->covalentBondOffsets.begin());
  this->covalentBondIndices.resize(2 * nCovU);
  std::vector<uint32_t> cursor(this->covalentBondOffsets.begin(),
                               this->covalentBondOffsets.begin() +
                                 static_cast<std::ptrdiff_t>(nAtomsU));
  for (size_t b = 0; b < nCovU; ++b) {
    const Eigen::Index bEigen = static_cast<Eigen::Index>(b);
    const size_t a = static_cast<size_t>(this->bondPartnersA[bEigen]);
    const size_t bb = static_cast<size_t>(this->bondPartnersB[bEigen]);
    this->covalentBondIndices[cursor[a]++] = static_cast<uint32_t>(b);
    this->covalentBondIndices[cursor[bb]++] = static_cast<uint32_t>(b);
  }
}

void
DPDSimulator::linkSlipHalfEdge(const size_t atomIdx, const int32_t halfEdge)
{
  const size_t heU = static_cast<size_t>(halfEdge);
  int32_t prev = -1;
  int32_t curr = this->slipHead[atomIdx];
  while (curr != -1 && curr < halfEdge) {
    prev = curr;
    curr = this->slipNext[static_cast<size_t>(curr)];
  }
  this->slipPrev[heU] = prev;
  this->slipNext[heU] = curr;
  if (prev != -1) {
    this->slipNext[static_cast<size_t>(prev)] = halfEdge;
  } else {
    this->slipHead[atomIdx] = halfEdge;
  }
  if (curr != -1) {
    this->slipPrev[static_cast<size_t>(curr)] = halfEdge;
  }
}

void
DPDSimulator::unlinkSlipHalfEdge(const size_t atomIdx, const int32_t halfEdge)
{
  const size_t heU = static_cast<size_t>(halfEdge);
  const int32_t prev = this->slipPrev[heU];
  const int32_t next = this->slipNext[heU];
  if (prev != -1) {
    this->slipNext[static_cast<size_t>(prev)] = next;
  } else {
    RUNTIME_EXP_IFN(
      this->slipHead[atomIdx] == halfEdge,
      "Invalid internal state: replacing slip-spring partner, but did not find "
      "it internally.");
    this->slipHead[atomIdx] = next;
  }
  if (next != -1) {
    this->slipPrev[static_cast<size_t>(next)] = prev;
  }
  this->slipPrev[heU] = -1;
  this->slipNext[heU] = -1;
}

void
DPDSimulator::resizeBondArrays(const Eigen::Index numTotal)
{
  this->bondPartnersA.conservativeResize(numTotal);
  this->bondPartnersB.conservativeResize(numTotal);
  this->bondTypes.conservativeResize(numTotal);
  this->bondBoxOffsets.conservativeResize(3 * numTotal);
}

void
DPDSimulator::resizeSlipSpringArrays(const size_t numSlip)
{
  this->slipSpringActive.resize(numSlip, 1);
  this->slipNext.resize(2 * numSlip, -1);
  this->slipPrev.resize(2 * numSlip, -1);
}

void
DPDSimulator::rebuildBondAdjacency()
{
  this->rebuildCovalentCSR();
  const size_t nAtomsU = static_cast<size_t>(this->numAtoms);
  const size_t nSlipU = static_cast<size_t>(this->numSlipSprings);
  this->slipHead.assign(nAtomsU, -1);
  this->slipNext.assign(2 * nSlipU, -1);
  this->slipPrev.assign(2 * nSlipU, -1);
  const size_t nCovU = static_cast<size_t>(this->numBonds);
  for (size_t s = 0; s < nSlipU; ++s) {
    const Eigen::Index bondEigen = static_cast<Eigen::Index>(nCovU + s);
    const size_t a = static_cast<size_t>(this->bondPartnersA[bondEigen]);
    const size_t b = static_cast<size_t>(this->bondPartnersB[bondEigen]);
    this->linkSlipHalfEdge(a, static_cast<int32_t>(2 * s));
    this->linkSlipHalfEdge(b, static_cast<int32_t>(2 * s + 1));
  }
}

void
DPDSimulator::ensureNeighbourListCurrent()
{
  if (!this->neighbourlistDirty) {
    return;
  }
  if (!(this->neighbourlist.getBox() == this->box)) {
    this->neighbourlist.initialize(
      this->coordinates,
      this->box,
      1.0 + this->resolveEffectiveVerletSkin(this->dt, 1.0));
  } else {
    this->neighbourlist.resetCoordinates(this->coordinates);
  }
  this->neighbourlistDirty = false;
}

double
DPDSimulator::resolveEffectiveVerletSkin(const double timeStep,
                                         const double cutoff) const noexcept
{
  if (this->verletSkinMode == VerletSkinMode::FIXED) {
    return this->verletSkin;
  }
  // the skin should not depend on the instantaneous temperature, which
  // getTargetKbT() returns without a thermostat
  const double kbT = this->hasThermostat() ? this->getTargetKbT() : 1.0;
  const double dispScale = timeStep * std::sqrt(kbT);
  return (dispScale <= 0.02 * cutoff) ? (0.35 * cutoff) : 0.0;
}

void
DPDSimulator::buildCellColorGroups(const int maxThreads)
{
  this->verletColorThreads = maxThreads;
  const size_t nx = static_cast<size_t>(this->verletGridDims[0]);
  const size_t ny = static_cast<size_t>(this->verletGridDims[1]);
  const size_t nz = static_cast<size_t>(this->verletGridDims[2]);
  const size_t hx = static_cast<size_t>(this->verletHalfSpan[0]);
  const size_t hy = static_cast<size_t>(this->verletHalfSpan[1]);
  const size_t hz = static_cast<size_t>(this->verletHalfSpan[2]);

  if (nx < 2 * hx + 1 || ny < 2 * hy + 1 || nz < 2 * hz + 1) {
    this->forwardHalfShellOffsets.clear();
    this->colorGroupBlocks.clear();
    return;
  }

  this->forwardHalfShellOffsets.clear();
  const int32_t hxI = static_cast<int32_t>(hx);
  const int32_t hyI = static_cast<int32_t>(hy);
  const int32_t hzI = static_cast<int32_t>(hz);
  for (int32_t dx = 1; dx <= hxI; ++dx) {
    this->forwardHalfShellOffsets.push_back({ dx, 0, 0 });
  }
  for (int32_t dy = 1; dy <= hyI; ++dy) {
    for (int32_t dx = -hxI; dx <= hxI; ++dx) {
      this->forwardHalfShellOffsets.push_back({ dx, dy, 0 });
    }
  }
  for (int32_t dz = 1; dz <= hzI; ++dz) {
    for (int32_t dy = -hyI; dy <= hyI; ++dy) {
      for (int32_t dx = -hxI; dx <= hxI; ++dx) {
        this->forwardHalfShellOffsets.push_back({ dx, dy, dz });
      }
    }
  }

  // Minimum race-free block width per axis for the forward half-shell
  // (dx in [-hx,+hx], dy in [-hy,+hy], dz in [0,+hz]):
  // - along Z, even blocks write into their own block + first hz slabs of the
  //   next odd block, so width >= hz prevents collisions.
  // - along Y/X, even blocks write +-h into adjacent odd blocks, so width
  //   >= 2*h prevents left/right writes into an odd block from colliding.
  const size_t minWz = hz;
  const size_t minWy = 2 * hy;
  const size_t minWx = 2 * hx;

  const size_t maxBz = (minWz > 0) ? (nz / (2 * minWz)) : 1;
  const size_t maxBy = (minWy > 0) ? (ny / (2 * minWy)) : 1;
  const size_t maxBx = (minWx > 0) ? (nx / (2 * minWx)) : 1;

  size_t need = static_cast<size_t>(std::max(1, maxThreads));
  const size_t Bz = (maxBz >= 2 && need > 1) ? std::min(need, maxBz) : 1;
  need = (need + Bz - 1) / Bz;
  const size_t By = (maxBy >= 2 && need > 1) ? std::min(need, maxBy) : 1;
  need = (need + By - 1) / By;
  const size_t Bx = (maxBx >= 2 && need > 1) ? std::min(need, maxBx) : 1;

  if (Bz * By * Bx < 2) {
    this->colorGroupBlocks.clear();
    return;
  }

  const auto splitAxis =
    [](const size_t n,
       const size_t blocksPerColor,
       std::array<std::vector<std::pair<size_t, size_t>>, 2>& intervals)
    -> size_t {
    intervals[0].clear();
    intervals[1].clear();
    if (blocksPerColor < 2) {
      intervals[0].emplace_back(size_t{ 0 }, n);
      return 1;
    }
    const size_t totalBlocks = 2 * blocksPerColor;
    intervals[0].reserve(blocksPerColor);
    intervals[1].reserve(blocksPerColor);
    for (size_t k = 0; k < totalBlocks; ++k) {
      const size_t lo = (k * n) / totalBlocks;
      const size_t hi = ((k + 1) * n) / totalBlocks;
      intervals[k & 1].emplace_back(lo, hi);
    }
    return 2;
  };

  std::array<std::vector<std::pair<size_t, size_t>>, 2> zRanges;
  std::array<std::vector<std::pair<size_t, size_t>>, 2> yRanges;
  std::array<std::vector<std::pair<size_t, size_t>>, 2> xRanges;
  const size_t nColZ = splitAxis(nz, Bz, zRanges);
  const size_t nColY = splitAxis(ny, By, yRanges);
  const size_t nColX = splitAxis(nx, Bx, xRanges);

  this->colorGroupBlocks.clear();
  this->colorGroupBlocks.reserve(nColZ * nColY * nColX);
  for (size_t cz = 0; cz < nColZ; ++cz) {
    for (size_t cy = 0; cy < nColY; ++cy) {
      for (size_t cx = 0; cx < nColX; ++cx) {
        std::vector<CellBlock> blocks;
        blocks.reserve(zRanges[cz].size() * yRanges[cy].size() *
                       xRanges[cx].size());
        for (const std::pair<size_t, size_t>& zr : zRanges[cz]) {
          for (const std::pair<size_t, size_t>& yr : yRanges[cy]) {
            for (const std::pair<size_t, size_t>& xr : xRanges[cx]) {
              blocks.push_back(CellBlock{ xr.first,
                                          xr.second,
                                          yr.first,
                                          yr.second,
                                          zr.first,
                                          zr.second });
            }
          }
        }
        if (!blocks.empty()) {
          this->colorGroupBlocks.push_back(std::move(blocks));
        }
      }
    }
  }
}

bool
DPDSimulator::needsVerletRebuild(const Eigen::VectorXd& coords,
                                 const double cutoff,
                                 const double effectiveSkin) const
{
  if (!this->verletValid || this->verletRefCoords.size() != coords.size() ||
      !APPROX_EQUAL(this->verletCutoff, cutoff, 1e-12) ||
      !APPROX_EQUAL(this->verletSkinBuilt, effectiveSkin, 1e-12) ||
      !(this->verletBox == this->box) || effectiveSkin <= 0.0) {
    return true;
  }

  const size_t nAtomsU = static_cast<size_t>(coords.size() / 3);
  const double* const cPtr = coords.data();
  const double* const refPtr = this->verletRefCoords.data();
  const double threshold = 0.25 * effectiveSkin * effectiveSkin;
  bool needsRebuild = false;
  const int maxThreads = this->getNumOmpThreads();
#pragma omp parallel for schedule(static)                                      \
  reduction(|| : needsRebuild) if (nAtomsU >= 4096 && maxThreads > 1)          \
  num_threads(maxThreads)
  for (size_t i = 0; i < nAtomsU; ++i) {
    const size_t base = 3 * i;
    const double dx = cPtr[base] - refPtr[base];
    const double dy = cPtr[base + 1] - refPtr[base + 1];
    const double dz = cPtr[base + 2] - refPtr[base + 2];
    // negated, so that NaN coordinates reach the validation of the rebuild
    needsRebuild = needsRebuild || !(dx * dx + dy * dy + dz * dz <= threshold);
  }
  return needsRebuild;
}

void
DPDSimulator::gatherSortedCoords(const Eigen::VectorXd& coords,
                                 const int maxThreads)
{
  const size_t nAtomsU = this->sortedToOrig.size();
  this->sortedCoords.resize(coords.size());
#pragma omp parallel for schedule(                                             \
    static) if (nAtomsU >= 4096 && maxThreads > 1) num_threads(maxThreads)
  for (size_t p = 0; p < nAtomsU; ++p) {
    this->sortedCoords.segment<3>(3 * static_cast<Eigen::Index>(p)) =
      coords.segment<3>(3 * static_cast<Eigen::Index>(this->sortedToOrig[p]));
  }
}

void
DPDSimulator::collectForwardCells(const size_t cx,
                                  const size_t cy,
                                  const size_t cz,
                                  std::vector<size_t>& cells) const
{
  const size_t nx = static_cast<size_t>(this->verletGridDims[0]);
  const size_t ny = static_cast<size_t>(this->verletGridDims[1]);
  const size_t nz = static_cast<size_t>(this->verletGridDims[2]);
  cells.clear();
  const auto addIfOccupied = [&](const size_t nc) {
    if (this->verletCellOffsets[nc + 1] > this->verletCellOffsets[nc]) {
      cells.push_back(nc);
    }
  };

  if ((this->verletHalfSpan == 1).all()) {
    // fast path for the common case, in the order of forwardHalfShellOffsets
    const size_t xm = (cx == 0) ? (nx - 1) : (cx - 1);
    const size_t xp = (cx + 1 == nx) ? 0 : (cx + 1);
    const size_t row = cy * nx;
    const size_t rowM = ((cy == 0) ? (ny - 1) : (cy - 1)) * nx;
    const size_t rowP = ((cy + 1 == ny) ? 0 : (cy + 1)) * nx;
    const size_t layer = cz * nx * ny;
    const size_t layerP = ((cz + 1 == nz) ? 0 : (cz + 1)) * nx * ny;
    addIfOccupied(layer + row + xp);
    for (const size_t rowStart :
         { layer + rowP, layerP + rowM, layerP + row, layerP + rowP }) {
      addIfOccupied(rowStart + xm);
      addIfOccupied(rowStart + cx);
      addIfOccupied(rowStart + xp);
    }
    return;
  }

  for (const std::array<int32_t, 3>& off : this->forwardHalfShellOffsets) {
    const size_t ncx = pylimer_tools::utils::wrapCellIndex(
      static_cast<long int>(cx) + static_cast<long int>(off[0]), nx);
    const size_t ncy = pylimer_tools::utils::wrapCellIndex(
      static_cast<long int>(cy) + static_cast<long int>(off[1]), ny);
    const size_t ncz = pylimer_tools::utils::wrapCellIndex(
      static_cast<long int>(cz) + static_cast<long int>(off[2]), nz);
    addIfOccupied(ncx + (ncy + ncz * ny) * nx);
  }
}

void
DPDSimulator::rebuildVerletList(const Eigen::VectorXd& coords,
                                const double cutoff,
                                const double effectiveSkin)
{
  const double rList = cutoff + effectiveSkin;
  if (!(this->neighbourlist.getBox() == this->box) ||
      !APPROX_EQUAL(this->neighbourlist.getCutoff(), rList, 1e-12)) {
    this->neighbourlist.initialize(coords, this->box, rList);
  } else {
    this->neighbourlist.resetCoordinates(coords);
  }

  if (effectiveSkin > 0.0) {
    // only needed to decide when to rebuild
    this->verletRefCoords = coords;
  }
  this->verletBox = this->box;
  this->verletCutoff = cutoff;
  this->verletSkinBuilt = effectiveSkin;

  const size_t nAtomsU = static_cast<size_t>(this->numAtoms);
  const std::span<const int> flatBuckets = this->neighbourlist.getFlatBuckets();
  const std::span<const size_t> bucketOffsets =
    this->neighbourlist.getBucketOffsets();
  this->sortedToOrig.assign(flatBuckets.begin(), flatBuckets.end());
  this->verletCellOffsets.assign(bucketOffsets.begin(), bucketOffsets.end());
  this->verletGridDims = this->neighbourlist.getNrOfBuckets();
  this->verletHalfSpan = this->neighbourlist.getDefaultHalfSpan();

  const int maxThreads = this->getNumOmpThreads();
  this->gatherSortedCoords(coords, maxThreads);

  const size_t nx = static_cast<size_t>(this->verletGridDims[0]);
  const size_t ny = static_cast<size_t>(this->verletGridDims[1]);
  const size_t nz = static_cast<size_t>(this->verletGridDims[2]);
  const size_t hx = static_cast<size_t>(this->verletHalfSpan[0]);
  const size_t hy = static_cast<size_t>(this->verletHalfSpan[1]);
  const size_t hz = static_cast<size_t>(this->verletHalfSpan[2]);
  const bool canHalfShell =
    (nx >= 2 * hx + 1) && (ny >= 2 * hy + 1) && (nz >= 2 * hz + 1);
  const double rListSq = rList * rList;
  const double* const sCoordsPtr = this->sortedCoords.data();

  const bool isOrtho = this->box.isOrthogonal();
  const double Lx = this->box.getLx();
  const double Ly = this->box.getLy();
  const double Lz = this->box.getLz();
  const double invLx = 1.0 / Lx;
  const double invLy = 1.0 / Ly;
  const double invLz = 1.0 / Lz;

  const auto withinListCutoff = [&](const double px,
                                    const double py,
                                    const double pz,
                                    const size_t q) -> bool {
    double dx = px - sCoordsPtr[3 * q];
    double dy = py - sCoordsPtr[3 * q + 1];
    double dz = pz - sCoordsPtr[3 * q + 2];
    if (isOrtho) {
      dx -= Lx * std::rint(dx * invLx);
      dy -= Ly * std::rint(dy * invLy);
      dz -= Lz * std::rint(dz * invLz);
    } else {
      Eigen::Vector3d dVec(dx, dy, dz);
      this->box.handlePBC(dVec);
      dx = dVec[0];
      dy = dVec[1];
      dz = dVec[2];
    }
    return (dx * dx + dy * dy + dz * dz) < rListSq;
  };

  // Partners of all beads, from the cells that `collectCells(c, cells)` returns
  // in addition to the later beads of the own cell c
  const auto buildPairList =
    [&](const std::function<void(size_t, std::vector<size_t>&)>& collectCells) {
      const size_t nCells = nx * ny * nz;
      this->verletPairOffsets.assign(nAtomsU + 1, 0);
      const size_t nChunks =
        (nAtomsU >= 2048 && maxThreads > 1)
          ? std::min<size_t>(static_cast<size_t>(maxThreads), nCells)
          : size_t{ 1 };
      std::vector<std::vector<int32_t>> chunkPartners(nChunks);

      pylimer_tools::utils::ParallelExceptionGuard exceptionGuard;
#pragma omp parallel for schedule(static, 1) if (nChunks > 1)                  \
  num_threads(static_cast<int>(nChunks))
      for (size_t t = 0; t < nChunks; ++t) {
        exceptionGuard.run([&]() {
          const size_t cBegin = (nCells * t) / nChunks;
          const size_t cEnd = (nCells * (t + 1)) / nChunks;
          std::vector<int32_t>& localPartners = chunkPartners[t];
          localPartners.reserve(
            (this->verletCellOffsets[cEnd] - this->verletCellOffsets[cBegin]) *
            16);
          std::vector<size_t> cells;
          for (size_t c = cBegin; c < cEnd; ++c) {
            const size_t pStart = this->verletCellOffsets[c];
            const size_t pEnd = this->verletCellOffsets[c + 1];
            if (pStart == pEnd) {
              continue;
            }
            collectCells(c, cells);
            for (size_t p = pStart; p < pEnd; ++p) {
              const double px = sCoordsPtr[3 * p];
              const double py = sCoordsPtr[3 * p + 1];
              const double pz = sCoordsPtr[3 * p + 2];
              const size_t beforeSize = localPartners.size();
              const auto addPartnersInRange = [&](const size_t qStart,
                                                  const size_t qEnd) {
                for (size_t q = qStart; q < qEnd; ++q) {
                  if (withinListCutoff(px, py, pz, q)) {
                    localPartners.push_back(static_cast<int32_t>(q));
                  }
                }
              };
              addPartnersInRange(p + 1, pEnd);
              for (const size_t nc : cells) {
                addPartnersInRange(this->verletCellOffsets[nc],
                                   this->verletCellOffsets[nc + 1]);
              }
              this->verletPairOffsets[p + 1] =
                static_cast<uint64_t>(localPartners.size() - beforeSize);
            }
          }
        });
      }
      exceptionGuard.rethrowIfException();

      std::partial_sum(this->verletPairOffsets.begin(),
                       this->verletPairOffsets.end(),
                       this->verletPairOffsets.begin());
      if (nChunks == 1) {
        this->verletPairPartners.swap(chunkPartners[0]);
        return;
      }
      this->verletPairPartners.resize(
        static_cast<size_t>(this->verletPairOffsets[nAtomsU]));
#pragma omp parallel for schedule(static, 1)                                   \
  num_threads(static_cast<int>(nChunks))
      for (size_t t = 0; t < nChunks; ++t) {
        const size_t firstAtom =
          this->verletCellOffsets[(nCells * t) / nChunks];
        std::copy(chunkPartners[t].begin(),
                  chunkPartners[t].end(),
                  this->verletPairPartners.data() +
                    this->verletPairOffsets[firstAtom]);
      }
    };

  if (canHalfShell) {
    this->buildCellColorGroups(maxThreads);
    if (effectiveSkin > 0.0) {
      buildPairList([&](const size_t c, std::vector<size_t>& cells) {
        this->collectForwardCells(c % nx, (c / nx) % ny, c / (nx * ny), cells);
      });
    } else {
      this->verletPairOffsets.clear();
      this->verletPairPartners.clear();
    }
  } else {
    // The stencil wraps onto itself along at least one axis: visit each
    // distinct neighbour cell once. Beads are sorted by cell, so q > p <=>
    // later cell.
    this->forwardHalfShellOffsets.clear();
    this->colorGroupBlocks.clear();
    const auto axisCells = [](const size_t center,
                              const size_t halfSpan,
                              const size_t n) -> std::pair<long int, long int> {
      const long int h = static_cast<long int>(halfSpan);
      const long int m = static_cast<long int>(n);
      const long int i = static_cast<long int>(center);
      return pylimer_tools::utils::isFullStencilAxis(h, m)
               ? std::pair<long int, long int>{ 0, m - 1 }
               : std::pair<long int, long int>{ i - h, i + h };
    };
    buildPairList([&](const size_t c, std::vector<size_t>& cells) {
      const std::pair<long int, long int> xRange = axisCells(c % nx, hx, nx);
      const std::pair<long int, long int> yRange =
        axisCells((c / nx) % ny, hy, ny);
      const std::pair<long int, long int> zRange =
        axisCells(c / (nx * ny), hz, nz);
      cells.clear();
      for (long int z = zRange.first; z <= zRange.second; ++z) {
        for (long int y = yRange.first; y <= yRange.second; ++y) {
          for (long int x = xRange.first; x <= xRange.second; ++x) {
            const size_t nc =
              pylimer_tools::utils::wrapCellIndex(x, nx) +
              (pylimer_tools::utils::wrapCellIndex(y, ny) +
               pylimer_tools::utils::wrapCellIndex(z, nz) * ny) *
                nx;
            if (nc > c) {
              cells.push_back(nc);
            }
          }
        }
      }
    });
  }

  this->verletRebuildCount += 1;
  this->verletValid = true;
  this->neighbourlistDirty = (&coords != &this->coordinates);
}

void
DPDSimulator::resetSlipSpringActivity(const size_t atomIdx)
{
  const int atomInt = static_cast<int>(atomIdx);
  if (this->slipSpringRedundancyHandling ==
      SlipSpringRedundancyHandling::FULL_FORCE) {
    // all slip-springs are initialised as active, and stay so
    this->metalSlipSpringTopologyDirty = true;
    return;
  }
  std::array<int, 16> smallPartners{};
  size_t nSmall = 0;
  bool useSet = false;
  std::unordered_set<int> largePartners;

  const auto addPartner = [&](const int partner) -> bool {
    if (!useSet) {
      for (size_t i = 0; i < nSmall; ++i) {
        if (smallPartners[i] == partner) {
          return false;
        }
      }
      if (nSmall < smallPartners.size()) {
        smallPartners[nSmall++] = partner;
        return true;
      }
      useSet = true;
      largePartners.reserve(smallPartners.size() * 2);
      for (size_t i = 0; i < nSmall; ++i) {
        largePartners.insert(smallPartners[i]);
      }
    }
    return largePartners.insert(partner).second;
  };

  for (const uint32_t bondIdx : this->covalentBondsOf(atomIdx)) {
    const Eigen::Index bondEigenIdx = static_cast<Eigen::Index>(bondIdx);
    const int partner = (this->bondPartnersA[bondEigenIdx] == atomInt)
                          ? this->bondPartnersB[bondEigenIdx]
                          : this->bondPartnersA[bondEigenIdx];
    addPartner(partner);
  }

  // Slip-spring half-edges are stored in ascending he order, hence ascending
  // bondIdx = numBonds + he / 2
  const size_t nCovU = static_cast<size_t>(this->numBonds);
  for (int32_t he = this->slipHead[atomIdx]; he != -1;
       he = this->slipNext[static_cast<size_t>(he)]) {
    const size_t s = static_cast<size_t>(he) / 2;
    const Eigen::Index bondEigenIdx = static_cast<Eigen::Index>(nCovU + s);
    const int partner = (this->bondPartnersA[bondEigenIdx] == atomInt)
                          ? this->bondPartnersB[bondEigenIdx]
                          : this->bondPartnersA[bondEigenIdx];
    this->slipSpringActive[s] =
      (partner != atomInt && addPartner(partner)) ? 1 : 0;
  }
  this->metalSlipSpringTopologyDirty = true;
}

void
DPDSimulator::configSlipSpringRedundancyHandling(
  const SlipSpringRedundancyHandling handling)
{
  if (handling == this->slipSpringRedundancyHandling) {
    return;
  }
  this->changeBonds(BondRange::SLIP_SPRINGS, [&]() {
    this->slipSpringRedundancyHandling = handling;
    this->resetSlipSpringActivity();
  });
}

/**
 * @brief Reset the offset required for the PBC bonds,
 *
 * This enables us having bonds longer than the box.
 * However, when calling this function, you reset that fact, i.e., only
 * call this if you are sure that you currently do not have bonds that
 * escape the box.
 *
 */
void
DPDSimulator::resetBondOffsets()
{
  const Eigen::Index total = this->bondPartnersA.size();
  this->bondBoxOffsets.resize(3 * total);
  const int maxThreads = this->getNumOmpThreads();
#pragma omp parallel for schedule(static) if (total >= 4096 && maxThreads > 1) \
  num_threads(maxThreads)
  for (Eigen::Index i = 0; i < total; ++i) {
    this->bondBoxOffsets.segment<3>(3 * i) = this->computeMinimumImageOffset(i);
  }
  this->markMetalTopologyDirty();
}

Eigen::Vector3d
DPDSimulator::computeMinimumImageOffset(const Eigen::Index bondIdx) const
{
  const Eigen::Vector3d distance =
    this->coordinates.segment<3>(
      3 * static_cast<Eigen::Index>(this->bondPartnersB[bondIdx])) -
    this->coordinates.segment<3>(
      3 * static_cast<Eigen::Index>(this->bondPartnersA[bondIdx]));
  return this->box.getOffset(distance);
}

void
DPDSimulator::resetBondOffset(const int bondIdx)
{
  this->bondBoxOffsets.segment<3>(3 * static_cast<Eigen::Index>(bondIdx)) =
    this->computeMinimumImageOffset(bondIdx);
  if (bondIdx < this->numBonds) {
    this->metalCovalentTopologyDirty = true;
  } else {
    this->metalSlipSpringTopologyDirty = true;
  }
}

int
DPDSimulator::getMaxBondsForType(const int atomType) const
{
  const auto it = this->maxBondsPerType.find(atomType);
  return it != this->maxBondsPerType.end() ? it->second : 0;
}

bool
DPDSimulator::areCovalentlyBonded(const size_t atomA, const size_t atomB) const
{
  const std::span<const uint32_t> bondsA = this->covalentBondsOf(atomA);
  const std::span<const uint32_t> bondsB = this->covalentBondsOf(atomB);
  const bool aSmaller = bondsA.size() <= bondsB.size();
  const std::span<const uint32_t> smaller = aSmaller ? bondsA : bondsB;
  const int otherInt = static_cast<int>(aSmaller ? atomB : atomA);
  for (const uint32_t bondIdx : smaller) {
    const Eigen::Index bondEigenIdx = static_cast<Eigen::Index>(bondIdx);
    if (this->bondPartnersA[bondEigenIdx] == otherInt ||
        this->bondPartnersB[bondEigenIdx] == otherInt) {
      return true;
    }
  }
  return false;
}

bool
DPDSimulator::computeIsRelocationTarget(const size_t atomIdx) const
{
  if (!this->isSlipSpringAnchorCandidate(atomIdx)) {
    return false;
  }
  const Eigen::Index atomEigen = static_cast<Eigen::Index>(atomIdx);
  if (this->idxFunctionalities[atomEigen] == 1) {
    return true; // chain end
  }
  // a bead next to one that slip-springs cannot move to, i.e., next to a
  // crosslink, acts as a chain end in the network, if enabled
  return this->allowRelocationInNetwork &&
         std::ranges::any_of(
           this->covalentBondsOf(atomIdx), [&](const uint32_t bondIdx) {
             return !this->isSlipSpringAnchorCandidate(
               this->otherBondEnd(static_cast<Eigen::Index>(bondIdx), atomIdx));
           });
}

void
DPDSimulator::rebuildRelocationTargets()
{
  this->chainEndIndices.clear();
  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    if (this->computeIsRelocationTarget(i)) {
      this->chainEndIndices.push_back(i);
    }
  }
  this->rebuildChainEndPositions();
}

void
DPDSimulator::rebuildChainEndPositions()
{
  this->chainEndPosition.assign(static_cast<size_t>(this->numAtoms), -1);
  for (size_t pos = 0; pos < this->chainEndIndices.size(); ++pos) {
    this->chainEndPosition[this->chainEndIndices[pos]] =
      static_cast<int32_t>(pos);
  }
}

void
DPDSimulator::computeInitialMoleculeIdx()
{
  // union-find over the covalent bonds
  std::vector<int> parent(static_cast<size_t>(this->numAtoms));
  std::iota(parent.begin(), parent.end(), 0);
  const auto findRoot = [&parent](int x) {
    while (parent[static_cast<size_t>(x)] != x) {
      parent[static_cast<size_t>(x)] =
        parent[static_cast<size_t>(parent[static_cast<size_t>(x)])];
      x = parent[static_cast<size_t>(x)];
    }
    return x;
  };
  for (Eigen::Index b = 0; b < static_cast<Eigen::Index>(this->numBonds); ++b) {
    const int rootA = findRoot(this->bondPartnersA[b]);
    const int rootB = findRoot(this->bondPartnersB[b]);
    if (rootA != rootB) {
      parent[static_cast<size_t>(rootA)] = rootB;
    }
  }
  this->initialMoleculeIdx.resize(static_cast<size_t>(this->numAtoms));
  for (int i = 0; i < this->numAtoms; ++i) {
    this->initialMoleculeIdx[static_cast<size_t>(i)] = findRoot(i);
  }
}

void
DPDSimulator::rebuildPairATable()
{
  if (this->pairAOverrides.empty()) {
    if (this->pairATable.size() > 0) {
      this->pairATable.resize(0, 0);
      this->metalPairTableDirty = true;
    }
    return;
  }
  // atom types never change, so the compact type indices are computed once
  if (this->uniqueAtomTypes.empty() && !this->atomTypes.empty()) {
    this->uniqueAtomTypes = this->atomTypes;
    pylimer_tools::utils::sort_remove_duplicates(this->uniqueAtomTypes);
    this->compactAtomTypeIdx.resize(this->atomTypes.size());
    for (size_t i = 0; i < this->atomTypes.size(); ++i) {
      this->compactAtomTypeIdx[i] = static_cast<int>(
        std::ranges::lower_bound(this->uniqueAtomTypes, this->atomTypes[i]) -
        this->uniqueAtomTypes.begin());
    }
  }
  const auto compactIdxOf = [this](const int type) -> Eigen::Index {
    const std::vector<int>::const_iterator it =
      std::ranges::lower_bound(this->uniqueAtomTypes, type);
    return (it != this->uniqueAtomTypes.end() && *it == type)
             ? static_cast<Eigen::Index>(it - this->uniqueAtomTypes.begin())
             : -1;
  };

  const Eigen::Index nTypes =
    static_cast<Eigen::Index>(this->uniqueAtomTypes.size());
  this->pairATable = Eigen::MatrixXd::Constant(nTypes, nTypes, this->A);
  for (const auto& [typePair, aij] : this->pairAOverrides) {
    const Eigen::Index idxI = compactIdxOf(typePair.first);
    const Eigen::Index idxJ = compactIdxOf(typePair.second);
    if (idxI >= 0 && idxJ >= 0) {
      this->pairATable(idxI, idxJ) = aij;
      this->pairATable(idxJ, idxI) = aij;
    }
  }
  this->metalPairTableDirty = true;
}

void
DPDSimulator::updateRelocationTargetStatus(const size_t atomIdx)
{
  const bool shouldBeTarget = this->computeIsRelocationTarget(atomIdx);
  if (shouldBeTarget == this->isRelocationTarget(atomIdx)) {
    return;
  }
  if (shouldBeTarget) {
    this->chainEndPosition[atomIdx] =
      static_cast<int32_t>(this->chainEndIndices.size());
    this->chainEndIndices.push_back(atomIdx);
    return;
  }
  // the order does not matter: fill the gap with the last entry
  const int32_t position = this->chainEndPosition[atomIdx];
  const size_t last = this->chainEndIndices.back();
  this->chainEndIndices[static_cast<size_t>(position)] = last;
  this->chainEndPosition[last] = position;
  this->chainEndIndices.pop_back();
  this->chainEndPosition[atomIdx] = -1;
}

/**
 * @brief Try to form as many bonds as we can
 *
 */
void
DPDSimulator::attemptBondFormation()
{
  if (this->bondsToForm <= 0 || this->numAtoms == 0) {
    return;
  }
  this->ensureNeighbourListCurrent();
  const double cutoff = this->bondFormationDistance;
  const double cutoffSq = cutoff * cutoff;
  const int maxBondsFrom =
    this->getMaxBondsForType(this->atomTypeBondFormationFrom);
  const int maxBondsTo =
    this->getMaxBondsForType(this->atomTypeBondFormationTo);

  std::vector<size_t> eligibleFromAtoms;
  eligibleFromAtoms.reserve(static_cast<size_t>(this->numAtoms));
  for (size_t atom_idx = 0; atom_idx < static_cast<size_t>(this->numAtoms);
       ++atom_idx) {
    if (this->atomTypes[atom_idx] == this->atomTypeBondFormationFrom &&
        this->idxFunctionalities[static_cast<Eigen::Index>(atom_idx)] <
          maxBondsFrom) {
      eligibleFromAtoms.push_back(atom_idx);
    }
  }
  if (eligibleFromAtoms.empty()) {
    return;
  }
  std::ranges::shuffle(eligibleFromAtoms, this->e2);

  // allocate possible neighbours
  Eigen::ArrayXi neighbors = Eigen::ArrayXi(
    computeNeighborBufferCap(this->numAtoms, cutoff, this->box.getVolume()));
  std::vector<int> possibleCandidates;
  Eigen::ArrayXi pendingFunctionalities = this->idxFunctionalities;
  std::unordered_map<size_t, std::vector<size_t>> pendingPartners;
  std::vector<long int> fromIndices;
  std::vector<long int> toIndices;
  std::vector<int> bondTypesToAdd;
  const int newBondType = this->slipspringBondType == 3 ? 4 : 3;

  for (const size_t atom_idx : eligibleFromAtoms) {
    const Eigen::Index atomEigenIdx = static_cast<Eigen::Index>(atom_idx);
    if (pendingFunctionalities[atomEigenIdx] >= maxBondsFrom) {
      continue;
    }
    possibleCandidates.clear();

    // find neighbours
    const int numNeighbors = this->neighbourlist.getIndicesCloseToCoordinates(
      neighbors, this->coordinates.segment<3>(3 * atomEigenIdx), cutoff);
    for (Eigen::Index neigh_idx = 0; neigh_idx < numNeighbors; ++neigh_idx) {
      // loop neighbours to find applicable partner
      const size_t j = static_cast<size_t>(neighbors[neigh_idx]);
      const Eigen::Index jEigen = static_cast<Eigen::Index>(j);
      if (atom_idx == j ||
          this->atomTypes[j] != this->atomTypeBondFormationTo ||
          pendingFunctionalities[jEigen] >= maxBondsTo ||
          (!this->allowIntramolecularBondFormation &&
           this->initialMoleculeIdx[atom_idx] == this->initialMoleculeIdx[j])) {
        continue;
      }
      Eigen::Vector3d vec = this->coordinates.segment<3>(3 * atomEigenIdx) -
                            this->coordinates.segment<3>(3 * jEigen);
      this->box.handlePBC(vec);
      if (vec.squaredNorm() > cutoffSq) {
        continue;
      }
      if (this->areCovalentlyBonded(atom_idx, j)) {
        continue;
      }
      const auto pendingIt = pendingPartners.find(atom_idx);
      if (pendingIt != pendingPartners.end() &&
          pylimer_tools::utils::contains(pendingIt->second, j)) {
        continue;
      }
      possibleCandidates.push_back(static_cast<int>(j));
    }

    if (possibleCandidates.empty()) {
      continue;
    }

    // yay, we can form a bond
    // NOTE: currently, we build only 1
    std::ranges::shuffle(possibleCandidates, this->e2);
    const size_t chosenPartner = static_cast<size_t>(possibleCandidates[0]);
    fromIndices.push_back(static_cast<long int>(atom_idx));
    toIndices.push_back(static_cast<long int>(chosenPartner));
    bondTypesToAdd.push_back(newBondType);
    pendingFunctionalities[atomEigenIdx] += 1;
    pendingFunctionalities[static_cast<Eigen::Index>(chosenPartner)] += 1;
    pendingPartners[atom_idx].push_back(chosenPartner);
    pendingPartners[chosenPartner].push_back(atom_idx);
    this->bondsToForm -= 1;
    if (this->bondsToForm <= 0) {
      break;
    }
  }

  if (!fromIndices.empty()) {
    this->addEdges(fromIndices, toIndices, bondTypesToAdd);
  }
}

void
DPDSimulator::addEdge(const long int fromIdx,
                      const long int toIdx,
                      const int edgeType)
{
  this->addEdges({ fromIdx }, { toIdx }, { edgeType });
}

void
DPDSimulator::addEdges(const std::vector<long int>& fromIndices,
                       const std::vector<long int>& toIndices,
                       const std::vector<int>& edgeTypesToAdd)
{
  INVALIDARG_EXP_IFN(
    fromIndices.size() == toIndices.size() &&
      fromIndices.size() == edgeTypesToAdd.size(),
    "fromIndices, toIndices, and edgeTypesToAdd must have the same size.");
  if (fromIndices.empty()) {
    return;
  }
  for (size_t bondIdx = 0; bondIdx < fromIndices.size(); ++bondIdx) {
    INVALIDINDEX_EXP_IFN(fromIndices[bondIdx] >= 0 &&
                           fromIndices[bondIdx] <
                             static_cast<long int>(this->numAtoms),
                         "Bond start atom index out of range.");
    INVALIDINDEX_EXP_IFN(toIndices[bondIdx] >= 0 &&
                           toIndices[bondIdx] <
                             static_cast<long int>(this->numAtoms),
                         "Bond end atom index out of range.");
    INVALIDARG_EXP_IFN(fromIndices[bondIdx] != toIndices[bondIdx],
                       "Self-loop bonds with oneself are not allowed.");
  }

  const int nNew = static_cast<int>(fromIndices.size());
  const Eigen::Index numSlip = static_cast<Eigen::Index>(this->numSlipSprings);
  const Eigen::Index oldTotal =
    static_cast<Eigen::Index>(this->numBonds) + numSlip;
  const Eigen::Index newTotal = oldTotal + static_cast<Eigen::Index>(nNew);
  INVALIDARG_EXP_IFN(newTotal <= std::numeric_limits<int>::max() / 2,
                     "Too many bonds for the DPDSimulator.");

  this->changeBonds(BondRange::ALL, [&]() {
    // allocate space for the new bonds once
    this->resizeBondArrays(newTotal);

    // move slip-springs to the end to make space for the new covalent bonds
    const auto moveSlipSpringsToEnd = [&](auto& values,
                                          const Eigen::Index valuesPerBond) {
      std::copy_backward(values.data() + valuesPerBond * (oldTotal - numSlip),
                         values.data() + valuesPerBond * oldTotal,
                         values.data() + valuesPerBond * newTotal);
    };
    moveSlipSpringsToEnd(this->bondPartnersA, 1);
    moveSlipSpringsToEnd(this->bondPartnersB, 1);
    moveSlipSpringsToEnd(this->bondTypes, 1);
    moveSlipSpringsToEnd(this->bondBoxOffsets, 3);

    std::vector<size_t> affectedAtoms;
    affectedAtoms.reserve(2 * fromIndices.size());
    for (int b = 0; b < nNew; ++b) {
      const int newBondIdx = this->numBonds + b;
      const long int fromIdx = fromIndices[static_cast<size_t>(b)];
      const long int toIdx = toIndices[static_cast<size_t>(b)];

      this->bondTypes[newBondIdx] = edgeTypesToAdd[static_cast<size_t>(b)];
      this->bondPartnersA[newBondIdx] = static_cast<int>(fromIdx);
      this->bondPartnersB[newBondIdx] = static_cast<int>(toIdx);
      this->resetBondOffset(newBondIdx);
      this->idxFunctionalities[fromIdx] += 1;
      this->idxFunctionalities[toIdx] += 1;
      affectedAtoms.push_back(static_cast<size_t>(fromIdx));
      affectedAtoms.push_back(static_cast<size_t>(toIdx));
    }
    this->numBonds += nNew;
    // Slip-spring half-edges use relative indices 0..numSlipSprings-1, so only
    // the covalent CSR needs rebuilding.
    this->rebuildCovalentCSR();
    this->anchorCandidatesValid = false;

    if (this->allowRelocationInNetwork) {
      // the neighbours of a new crosslink become relocation targets
      const size_t numNewlyBonded = affectedAtoms.size();
      for (size_t i = 0; i < numNewlyBonded; ++i) {
        for (const uint32_t bondIdx : this->covalentBondsOf(affectedAtoms[i])) {
          const Eigen::Index bond = static_cast<Eigen::Index>(bondIdx);
          affectedAtoms.push_back(
            static_cast<size_t>(this->bondPartnersA[bond]));
          affectedAtoms.push_back(
            static_cast<size_t>(this->bondPartnersB[bond]));
        }
      }
    }
    pylimer_tools::utils::sort_remove_duplicates(affectedAtoms);
    for (const size_t atomIdx : affectedAtoms) {
      this->resetSlipSpringActivity(atomIdx);
      this->updateRelocationTargetStatus(atomIdx);
    }
    this->markMetalCovalentTopologyDirty();
  });

#ifndef NDEBUG
  this->validateState();
#endif
}

void
DPDSimulator::deformBoxImmediately(const pylimer_tools::entities::Box& newBox)
{
  this->deformBoxImmediatelyImpl(newBox, true);
}

void
DPDSimulator::deformBoxImmediatelyImpl(
  const pylimer_tools::entities::Box& newBox,
  const bool refreshState)
{
  const pylimer_tools::entities::Box previousBox = this->box;
  this->box = newBox;
  assert(newBox == this->box);
  previousBox.adjustVectorsTo(this->bondBoxOffsets, newBox);
  previousBox.adjustPositionsTo(this->coordinates, newBox);

  this->verletValid = false;
  this->neighbourlistDirty = true;
  this->metalStateDirty = true;
  this->markMetalTopologyDirty();

  if (refreshState) {
    this->refreshCurrentState();
    this->ensureNeighbourListCurrent();
  }
}

/**
 * @brief Determine the temperature of the system
 *
 * @param velocities
 * @return double
 */
double
DPDSimulator::computeTemperature(const Eigen::VectorXd& velocities)
{
  if (velocities.size() == 0) {
    return 0.0;
  }
  // configuration
  constexpr double dim = 3;
  constexpr double kb = 1.0;
  constexpr double m = 1.0;

  const double KE = 0.5 * m * velocities.squaredNorm();

  return KE /
         ((dim / 2.) * (static_cast<double>(velocities.size()) / dim) * kb);
}

Eigen::Matrix3d
DPDSimulator::addBondForces(Eigen::VectorXd& forces,
                            const Eigen::VectorXd& coords,
                            const double scale,
                            const BondRange range) const
{
  // Each atom gathers the forces of its own bonds, i.e., each bond is evaluated
  // twice, but no two threads ever write to the same atom.
  const auto addBond = [&](const Eigen::Index bondIdx,
                           const double sign,
                           const double restLength,
                           Eigen::Vector3d& force,
                           SymmetricSum& virial) {
    const Eigen::Vector3d bondVector = this->computeBondVector(coords, bondIdx);
    // U = k/2 (|r| - r0)^2  ->  F = k (1 - r0 / |r|) r
    double stiffness = this->k;
    if (restLength > 0.0) {
      const double length = bondVector.norm();
      stiffness *= length > 0.0 ? (1.0 - restLength / length) : 0.0;
    }
    force += (sign * stiffness) * bondVector;
    virial.add(-0.5 * stiffness, bondVector);
  };

  return sumOverAtoms(
    static_cast<size_t>(this->numAtoms),
    this->getNumOmpThreads(),
    [&](const size_t i, SymmetricSum& virial) {
      if (range == BondRange::SLIP_SPRINGS && this->slipHead[i] == -1) {
        return;
      }
      const int atomInt = static_cast<int>(i);
      Eigen::Vector3d force = Eigen::Vector3d::Zero();
      if (range == BondRange::ALL) {
        for (const uint32_t bondIdx : this->covalentBondsOf(i)) {
          const Eigen::Index b = static_cast<Eigen::Index>(bondIdx);
          const int partnerA = this->bondPartnersA[b];
          const int partnerB = this->bondPartnersB[b];
          // no net force from a (box-spanning) bond of a bead with itself
          const double sign =
            partnerA == partnerB ? 0.0 : (partnerA == atomInt ? 1.0 : -1.0);
          // the rest length applies to covalent bonds only
          addBond(b, sign, this->bondRestLength, force, virial);
        }
      }
      for (int32_t he = this->slipHead[i]; he != -1;
           he = this->slipNext[static_cast<size_t>(he)]) {
        const size_t s = static_cast<size_t>(he) / 2;
        if (this->slipSpringActive[s] != 0) {
          addBond(static_cast<Eigen::Index>(this->numBonds) +
                    static_cast<Eigen::Index>(s),
                  (he % 2 == 0) ? 1.0 : -1.0,
                  0.0,
                  force,
                  virial);
        }
      }
      forces.segment<3>(3 * static_cast<Eigen::Index>(i)) += scale * force;
    });
}

Eigen::Matrix3d
DPDSimulator::computeKineticVirial() const
{
  return sumOverAtoms(static_cast<size_t>(this->numAtoms),
                      this->getNumOmpThreads(),
                      [&](const size_t i, SymmetricSum& virial) {
                        virial.add(1.0,
                                   this->currentVelocities.segment<3>(
                                     3 * static_cast<Eigen::Index>(i)));
                      });
}

void
DPDSimulator::changeBonds(const BondRange affected,
                          const std::function<void()>& change)
{
  if (this->forcesDirty) {
    change();
    return;
  }
  // re-evaluate everything if the change throws, or is itself nested
  this->forcesDirty = true;
  // the current forces may be on the GPU only
  const bool forcesOnGpu = this->metalHasAuthoritativeState;
  if (forcesOnGpu && affected == BondRange::SLIP_SPRINGS) {
    const size_t nAtomsU = static_cast<size_t>(this->numAtoms);
    if (this->slipDeltaStamp.size() < nAtomsU ||
        this->slipDeltaCurrentStamp == std::numeric_limits<uint32_t>::max()) {
      this->slipDeltaStamp.assign(nAtomsU, 0u);
      this->slipDeltaSlot.assign(nAtomsU, 0u);
      this->slipDeltaCurrentStamp = 1u;
    } else {
      this->slipDeltaCurrentStamp += 1u;
    }
    const uint32_t stamp = this->slipDeltaCurrentStamp;
    this->slipDeltaIndices.clear();
    this->slipDeltaValues.clear();

    const auto addDelta = [&](const uint32_t atomIdx,
                              const Eigen::Vector3d& vec) {
      if (this->slipDeltaStamp[atomIdx] != stamp) {
        this->slipDeltaStamp[atomIdx] = stamp;
        this->slipDeltaSlot[atomIdx] =
          static_cast<uint32_t>(this->slipDeltaIndices.size());
        this->slipDeltaIndices.push_back(atomIdx);
        this->slipDeltaValues.push_back(vec);
      } else {
        this->slipDeltaValues[this->slipDeltaSlot[atomIdx]] += vec;
      }
    };

    const auto accumulateSlipSpringDeltas = [&](const double scale) {
      const Eigen::Index nCov = static_cast<Eigen::Index>(this->numBonds);
      const Eigen::Index nSlip =
        static_cast<Eigen::Index>(this->numSlipSprings);
      const double scaledK = scale * this->k;
      for (Eigen::Index s = 0; s < nSlip; ++s) {
        if (this->slipSpringActive[static_cast<size_t>(s)] == 0) {
          continue;
        }
        const Eigen::Index bondIdx = nCov + s;
        const uint32_t a = static_cast<uint32_t>(this->bondPartnersA[bondIdx]);
        const uint32_t b = static_cast<uint32_t>(this->bondPartnersB[bondIdx]);
        if (a == b) {
          continue;
        }
        const Eigen::Vector3d f =
          scaledK * this->computeBondVector(this->coordinates, bondIdx);
        addDelta(a, f);
        addDelta(b, -f);
      }
    };

    accumulateSlipSpringDeltas(-1.0);
    change();
    accumulateSlipSpringDeltas(1.0);

#ifdef USE_METAL
    this->metalBackend->addSparseForceDeltas(this->slipDeltaIndices,
                                             this->slipDeltaValues);
#endif
    this->forcesDirty = false;
    return;
  }

  Eigen::VectorXd delta;
  if (forcesOnGpu) {
    delta = Eigen::VectorXd::Zero(this->coordinates.size());
  }
  Eigen::VectorXd& forces = forcesOnGpu ? delta : this->currentForces;

  this->addBondForces(forces, this->coordinates, -1.0, affected);
  change();
  this->addBondForces(forces, this->coordinates, 1.0, affected);

  if (forcesOnGpu) {
#ifdef USE_METAL
    this->metalBackend->addToForces(delta);
#endif
  } else {
    this->metalStateDirty = true;
  }
  this->forcesDirty = false;
}

template<bool DissipativeOnly>
void
DPDSimulator::accumulatePairForces(Eigen::VectorXd& forces,
                                   Eigen::Matrix3d& virial,
                                   const Eigen::VectorXd& velocities,
                                   const double timeStep,
                                   const double cutoff,
                                   const double velocityScale)
{
  if (this->numAtoms <= 1) {
    return;
  }
  const int maxThreads = this->getNumOmpThreads();
  const size_t maxThreadsU = static_cast<size_t>(maxThreads);
  const size_t nAtomsU = static_cast<size_t>(this->numAtoms);
  const bool usePairATable = !DissipativeOnly && this->pairATable.size() > 0;
  this->sortedVels.resize(velocities.size());
  this->sortedForces.resize(forces.size());
  if (usePairATable) {
    this->sortedCompactTypeIdx.resize(nAtomsU);
  }
#pragma omp parallel for schedule(                                             \
    static) if (nAtomsU >= 4096 && maxThreads > 1) num_threads(maxThreads)
  for (size_t p = 0; p < nAtomsU; ++p) {
    const size_t orig = static_cast<size_t>(this->sortedToOrig[p]);
    const Eigen::Index orig3 = 3 * static_cast<Eigen::Index>(orig);
    const Eigen::Index p3 = 3 * static_cast<Eigen::Index>(p);
    this->sortedVels[p3] = velocities[orig3];
    this->sortedVels[p3 + 1] = velocities[orig3 + 1];
    this->sortedVels[p3 + 2] = velocities[orig3 + 2];
    this->sortedForces.segment<3>(p3).setZero();
    if (usePairATable) {
      this->sortedCompactTypeIdx[p] = this->compactAtomTypeIdx[orig];
    }
  }

  const double cutoffSq = cutoff * cutoff;
  const double invCutoff = 1.0 / cutoff;
  const double sigmaOverSqrtDt = this->sigma / std::sqrt(timeStep);
  const double scaledGamma = this->gamma * velocityScale;
  const bool conservativeVirialOnly =
    this->pairVirialContribution == PairVirialContribution::CONSERVATIVE_ONLY;
  const bool useVerletList = !this->verletPairOffsets.empty();
  const bool useParallelColoring = (maxThreads > 1) &&
                                   !this->colorGroupBlocks.empty() &&
                                   (this->numAtoms >= 256);

  const bool isOrtho = this->box.isOrthogonal();
  const double Lx = this->box.getLx();
  const double Ly = this->box.getLy();
  const double Lz = this->box.getLz();
  const double invLx = 1.0 / Lx;
  const double invLy = 1.0 / Ly;
  const double invLz = 1.0 / Lz;

  const double* const sCoordsPtr = this->sortedCoords.data();
  const double* const sVelsPtr = this->sortedVels.data();
  double* const sForcesPtr = this->sortedForces.data();

  const auto evaluatePairHoisted = [&](const size_t p,
                                       const double px,
                                       const double py,
                                       const double pz,
                                       const double vpx,
                                       const double vpy,
                                       const double vpz,
                                       double& fpx,
                                       double& fpy,
                                       double& fpz,
                                       const size_t q,
                                       const double* const aRowP,
                                       std::mt19937& localRng,
                                       RandomForceSampler& localDist,
                                       SymmetricSum& localStress) {
    const size_t q3 = 3 * q;
    double dx = px - sCoordsPtr[q3];
    double dy = py - sCoordsPtr[q3 + 1];
    double dz = pz - sCoordsPtr[q3 + 2];
    if (isOrtho) {
      dx -= Lx * std::rint(dx * invLx);
      dy -= Ly * std::rint(dy * invLy);
      dz -= Lz * std::rint(dz * invLz);
    } else {
      Eigen::Vector3d dVec(dx, dy, dz);
      this->box.handlePBC(dVec);
      dx = dVec[0];
      dy = dVec[1];
      dz = dVec[2];
    }
    const double rNorm2 = dx * dx + dy * dy + dz * dz;
    if (rNorm2 >= cutoffSq) {
      return;
    }
    if (rNorm2 == 0.0) {
      if constexpr (DissipativeOnly) {
        return; // already reported
      }
      std::cerr << "WARNING: zero distance between atoms "
                << this->sortedToOrig[p] << " and " << this->sortedToOrig[q]
                << "." << std::endl;
      return;
    }

    const double rNorm = std::sqrt(rNorm2);
    const double invR = 1.0 / rNorm;
    const double weightR = 1.0 - rNorm * invCutoff;
    const double weightD = weightR * weightR;
    const double nx = dx * invR;
    const double ny = dy * invR;
    const double nz = dz * invR;

    const double dvx = vpx - sVelsPtr[q3];
    const double dvy = vpy - sVelsPtr[q3 + 1];
    const double dvz = vpz - sVelsPtr[q3 + 2];
    const double rijDotVij = nx * dvx + ny * dvy + nz * dvz;
    const double gammaTerm = scaledGamma * weightD * rijDotVij;

    double conservativeForce = 0.0;
    double pairForceConst = -gammaTerm;
    if constexpr (!DissipativeOnly) {
      const double aij =
        usePairATable ? aRowP[this->sortedCompactTypeIdx[q]] : this->A;
      conservativeForce = aij * weightR;
      pairForceConst = conservativeForce - gammaTerm;
      pairForceConst += (weightR * sigmaOverSqrtDt) * localDist(localRng);
    }

    const double fx = pairForceConst * nx;
    const double fy = pairForceConst * ny;
    const double fz = pairForceConst * nz;
    fpx += fx;
    fpy += fy;
    fpz += fz;
    sForcesPtr[q3] -= fx;
    sForcesPtr[q3 + 1] -= fy;
    sForcesPtr[q3 + 2] -= fz;

    const double virialConst =
      conservativeVirialOnly ? conservativeForce : pairForceConst;
    const double vx = virialConst * nx;
    const double vy = virialConst * ny;
    const double vz = virialConst * nz;
    localStress.xx += vx * dx;
    localStress.yy += vy * dy;
    localStress.zz += vz * dz;
    localStress.xy += vx * dy;
    localStress.xz += vx * dz;
    localStress.yz += vy * dz;
  };

  const size_t nx = static_cast<size_t>(this->verletGridDims[0]);
  const size_t ny = static_cast<size_t>(this->verletGridDims[1]);
  const size_t nz = static_cast<size_t>(this->verletGridDims[2]);
  const size_t nxy = nx * ny;

  const auto evaluateCell = [&](const size_t c,
                                const size_t cx,
                                const size_t cy,
                                const size_t cz,
                                std::vector<size_t>& nbrCells,
                                std::mt19937& localRng,
                                RandomForceSampler& localDist,
                                SymmetricSum& localStress) {
    const size_t pStart = this->verletCellOffsets[c];
    const size_t pEnd = this->verletCellOffsets[c + 1];
    if (pStart == pEnd) {
      return;
    }
    if (useVerletList) {
      for (size_t p = pStart; p < pEnd; ++p) {
        const size_t p3 = 3 * p;
        const double px = sCoordsPtr[p3];
        const double py = sCoordsPtr[p3 + 1];
        const double pz = sCoordsPtr[p3 + 2];
        const double vpx = sVelsPtr[p3];
        const double vpy = sVelsPtr[p3 + 1];
        const double vpz = sVelsPtr[p3 + 2];
        double fpx = 0.0;
        double fpy = 0.0;
        double fpz = 0.0;
        const double* const aRowP =
          usePairATable
            ? this->pairATable.col(this->sortedCompactTypeIdx[p]).data()
            : nullptr;
        const uint64_t kStart = this->verletPairOffsets[p];
        const uint64_t kEnd = this->verletPairOffsets[p + 1];
        for (uint64_t pairIdx = kStart; pairIdx < kEnd; ++pairIdx) {
          evaluatePairHoisted(
            p,
            px,
            py,
            pz,
            vpx,
            vpy,
            vpz,
            fpx,
            fpy,
            fpz,
            static_cast<size_t>(
              this->verletPairPartners[static_cast<size_t>(pairIdx)]),
            aRowP,
            localRng,
            localDist,
            localStress);
        }
        sForcesPtr[p3] += fpx;
        sForcesPtr[p3 + 1] += fpy;
        sForcesPtr[p3 + 2] += fpz;
      }
      return;
    }

    this->collectForwardCells(cx, cy, cz, nbrCells);
    for (size_t p = pStart; p < pEnd; ++p) {
      const size_t p3 = 3 * p;
      const double px = sCoordsPtr[p3];
      const double py = sCoordsPtr[p3 + 1];
      const double pz = sCoordsPtr[p3 + 2];
      const double vpx = sVelsPtr[p3];
      const double vpy = sVelsPtr[p3 + 1];
      const double vpz = sVelsPtr[p3 + 2];
      double fpx = 0.0;
      double fpy = 0.0;
      double fpz = 0.0;
      const double* const aRowP =
        usePairATable
          ? this->pairATable.col(this->sortedCompactTypeIdx[p]).data()
          : nullptr;
      for (size_t q = p + 1; q < pEnd; ++q) {
        evaluatePairHoisted(p,
                            px,
                            py,
                            pz,
                            vpx,
                            vpy,
                            vpz,
                            fpx,
                            fpy,
                            fpz,
                            q,
                            aRowP,
                            localRng,
                            localDist,
                            localStress);
      }
      for (const size_t nc : nbrCells) {
        const size_t qStart = this->verletCellOffsets[nc];
        const size_t qEnd = this->verletCellOffsets[nc + 1];
        for (size_t q = qStart; q < qEnd; ++q) {
          evaluatePairHoisted(p,
                              px,
                              py,
                              pz,
                              vpx,
                              vpy,
                              vpz,
                              fpx,
                              fpy,
                              fpz,
                              q,
                              aRowP,
                              localRng,
                              localDist,
                              localStress);
        }
      }
      sForcesPtr[p3] += fpx;
      sForcesPtr[p3 + 1] += fpy;
      sForcesPtr[p3 + 2] += fpz;
    }
  };

  if (!useParallelColoring) {
    RandomForceSampler localDist(this->uniform_rand_mean0std1,
                                 this->randomForceDistribution);
    SymmetricSum localStress;
    std::vector<size_t> nbrCells;

    for (size_t cz = 0; cz < nz; ++cz) {
      const size_t zOff = cz * nxy;
      for (size_t cy = 0; cy < ny; ++cy) {
        const size_t yzOff = zOff + cy * nx;
        for (size_t cx = 0; cx < nx; ++cx) {
          evaluateCell(
            yzOff + cx, cx, cy, cz, nbrCells, this->e2, localDist, localStress);
        }
      }
    }
    virial += localStress.toMatrix();
  } else {
    // summed up in the order of the threads, for reproducible rounding
    std::vector<SymmetricSum> threadStress(maxThreadsU);
    pylimer_tools::utils::ParallelExceptionGuard exceptionGuard;
#pragma omp parallel num_threads(maxThreads)
    {
#ifdef OPENMP_FOUND
      const int tid = omp_get_thread_num();
      const int numThreads = omp_get_num_threads();
#else
      const int tid = 0;
      const int numThreads = 1;
#endif
      std::mt19937& localRng = (numThreads == 1)
                                 ? this->e2
                                 : this->threadRNGs[static_cast<size_t>(tid)];
      RandomForceSampler localDist(this->uniform_rand_mean0std1,
                                   this->randomForceDistribution);
      SymmetricSum localStress;
      std::vector<size_t> nbrCells;

      for (const std::vector<CellBlock>& colorBlocks : this->colorGroupBlocks) {
#pragma omp for schedule(static, 1)
        for (size_t bIdx = 0; bIdx < colorBlocks.size(); ++bIdx) {
          // collecting the neighbour cells can allocate
          exceptionGuard.run([&]() {
            const CellBlock& blk = colorBlocks[bIdx];
            for (size_t cz = blk.z0; cz < blk.z1; ++cz) {
              const size_t zOff = cz * nxy;
              for (size_t cy = blk.y0; cy < blk.y1; ++cy) {
                const size_t yzOff = zOff + cy * nx;
                for (size_t cx = blk.x0; cx < blk.x1; ++cx) {
                  evaluateCell(yzOff + cx,
                               cx,
                               cy,
                               cz,
                               nbrCells,
                               localRng,
                               localDist,
                               localStress);
                }
              }
            }
          });
        }
      }

      threadStress[static_cast<size_t>(tid)] = localStress;
    }
    exceptionGuard.rethrowIfException();
    for (const SymmetricSum& threadSum : threadStress) {
      virial += threadSum.toMatrix();
    }
  }

  double* const forcesPtr = forces.data();
#pragma omp parallel for schedule(                                             \
    static) if (nAtomsU >= 4096 && maxThreads > 1) num_threads(maxThreads)
  for (size_t p = 0; p < nAtomsU; ++p) {
    const size_t p3 = 3 * p;
    const size_t orig3 = 3 * static_cast<size_t>(this->sortedToOrig[p]);
    forcesPtr[orig3] += sForcesPtr[p3];
    forcesPtr[orig3 + 1] += sForcesPtr[p3 + 1];
    forcesPtr[orig3 + 2] += sForcesPtr[p3 + 2];
  }
}

/**
 * @brief Compute the force vector, and return the pressure
 *
 * @param forces
 * @param stressTensor
 * @param coords
 * @param velocities
 * @param timer
 * @param dt
 * @param cutoff
 * @return double
 */
double
DPDSimulator::computeForces(
  Eigen::VectorXd& forces,
  Eigen::Matrix3d& stressTensor,
  const Eigen::VectorXd& coords,
  const Eigen::VectorXd& velocities,
  pylimer_tools::utils::PerformanceTimer<static_cast<size_t>(
    DPDPerformanceSections::NUM_PERFORMANCE_SECTIONS)>& timer,
  const double timeStep,
  const double cutoff)
{
  // initialisation
  INVALIDARG_EXP_IFN(cutoff > 0.0, "Cutoff must be positive.");
  INVALIDARG_EXP_IFN(timeStep > 0.0, "Time step must be positive.");
  assert(coords.size() == velocities.size());
  assert(forces.size() == coords.size());

  if (this->getEffectiveBackend() == DPDBackend::METAL) {
#ifdef USE_METAL
    if (this->numAtoms == 0) {
      forces.setZero();
      stressTensor.setZero();
      return 0.0;
    }
    const bool sameState = (&coords == &this->coordinates) &&
                           (&velocities == &this->currentVelocities);
    if (sameState) {
      this->ensureMetalBackendReady();
    } else {
      this->ensureMetalBackendCreated();
      // velocitiesPlus is unused and forces is overwritten by the force pass;
      // upload zeros so that an uninitialised output buffer is accepted
      const Eigen::VectorXd zeros = Eigen::VectorXd::Zero(coords.size());
      this->metalBackend->uploadState(
        coords, velocities, zeros, zeros, this->box);
      this->uploadMetalTopologyIfDirty();
    }

    timer.section(sectionIdx(DPDPerformanceSections::PAIR_FORCE));
    const MetalDPDStepResult res = this->metalBackend->computeForcesOnly(
      this->metalForceParams(timeStep, cutoff), true);
    this->metalStepCounter = this->metalBackend->getStepCounter();
    this->metalBackend->downloadForcesOnly(forces);
    this->metalStateDirty = (!sameState || (&forces != &this->currentForces));

    stressTensor = res.stressTensor;
    return res.virialPressure;
#endif
  }

  if (&forces == &this->currentForces) {
    this->metalStateDirty = true;
  }

  forces.setZero();

  // actual computation
  // (attractive) bond forces
  timer.section(sectionIdx(DPDPerformanceSections::BOND_FORCE));
#ifndef NDEBUG
  const double halfMinBoxL = 0.5 * this->box.getMinPerpendicularThickness();
  for (Eigen::Index i = 0; i < this->bondPartnersA.size(); ++i) {
    const Eigen::Vector3d bondVector = this->computeBondVector(coords, i);
    if (this->assumeBoxLargeEnough && bondVector.norm() > halfMinBoxL) {
      std::cerr
        << "WARNING: Bond " << i << " has length " << bondVector.norm()
        << ", which violates the assumption that the box is large enough"
        << std::endl;
    }
    if (!this->assumeBoxLargeEnough &&
        !this->box.getOffset(bondVector).isZero(1e-9)) {
      std::cerr << "INFO: Bond " << i << " spans more than one image."
                << std::endl;
    }
  }
#endif
  // attractive force -> reduces pressure in the system
  stressTensor = this->addBondForces(forces, coords, 1.0, BondRange::ALL);

  timer.section(sectionIdx(DPDPerformanceSections::PAIR_FORCE));

  if (this->numAtoms > 1) {
    const int maxThreads = this->getNumOmpThreads();
    const size_t maxThreadsU = static_cast<size_t>(maxThreads);
    if (maxThreads > 1 && this->threadRNGs.size() < maxThreadsU) {
      this->initThreadRNGs();
    }

    const double effectiveSkin =
      this->resolveEffectiveVerletSkin(timeStep, cutoff);
    if (this->needsVerletRebuild(coords, cutoff, effectiveSkin)) {
      this->rebuildVerletList(coords, cutoff, effectiveSkin);
    } else {
      if (this->verletColorThreads != maxThreads) {
        this->buildCellColorGroups(maxThreads);
      }
      this->gatherSortedCoords(coords, maxThreads);
    }
    this->accumulatePairForces<false>(
      forces, stressTensor, velocities, timeStep, cutoff);
  }

  stressTensor /= this->box.getVolume();
  assert(stressTensor.allFinite());
  return stressTensor.trace() / 3.;
}

/**
 * @brief Register a set of atoms and time for being measured for msd
 *
 * @param atomIdsToMeasure
 */
void
DPDSimulator::startMeasuringMSDForAtoms(
  const std::vector<size_t>& atomIdsToMeasure)
{
  INVALIDARG_EXP_IFN(!atomIdsToMeasure.empty(),
                     "Require at least one atom to measure the MSD of.");
  INVALIDARG_EXP_IFN(this->numAtoms <= std::numeric_limits<int>::max() / 3,
                     "Too many atoms to measure the MSD.");
  // Translate atom IDS to indices of the local structure
  std::unordered_map<long int, int> indexOfAtomId;
  indexOfAtomId.reserve(atomIdsToMeasure.size());
  for (const size_t atomId : atomIdsToMeasure) {
    indexOfAtomId.emplace(static_cast<long int>(atomId), -1);
  }
  for (size_t i = 0; i < this->atomIds.size(); ++i) {
    const std::unordered_map<long int, int>::iterator it =
      indexOfAtomId.find(this->atomIds[i]);
    if (it != indexOfAtomId.end()) {
      it->second = static_cast<int>(i);
    }
  }
  Eigen::ArrayXi coordinateIndices =
    Eigen::ArrayXi(static_cast<Eigen::Index>(3 * atomIdsToMeasure.size()));
  for (size_t i = 0; i < atomIdsToMeasure.size(); ++i) {
    const int index =
      indexOfAtomId.at(static_cast<long int>(atomIdsToMeasure[i]));
    INVALIDARG_EXP_IFN(index >= 0,
                       "There is no atom with the ID " +
                         std::to_string(atomIdsToMeasure[i]) + ".");
    for (int dir = 0; dir < 3; ++dir) {
      coordinateIndices[static_cast<Eigen::Index>(3 * i) + dir] =
        3 * index + dir;
    }
  }

  // Remember to measure these relative to the current time-step
  msdMeasuredIndices.push_back(coordinateIndices);
  msdOrigins.push_back(this->coordinates(coordinateIndices));
  msdOriginTimesteps.push_back(static_cast<size_t>(this->currentStep));
}

bool
DPDSimulator::acceptMetropolisMove(const double deltaEnergy,
                                   const double kbT,
                                   const double proposalRatio)
{
  if (proposalRatio <= 0.0 || (kbT <= 0.0 && deltaEnergy > 0.0)) {
    return false;
  }
  const double boltzmannFactor =
    kbT > 0.0
      ? std::exp(-deltaEnergy / kbT)
      : (deltaEnergy < 0.0 ? std::numeric_limits<double>::infinity() : 1.0);
  const double factor = boltzmannFactor * proposalRatio;
  return factor >= 1.0 || this->uniform_rand_between_0_1(this->e2) < factor;
}

double
DPDSimulator::relocationProposalWeight(const size_t atomA,
                                       const size_t atomB,
                                       Eigen::ArrayXi& neighbours,
                                       std::vector<size_t>& candidates,
                                       const int numCandidatesOfA)
{
  const auto weightOfEnd = [&](const size_t end, const int knownCount) {
    if (!this->isRelocationTarget(end)) {
      return 0.0;
    }
    const int count =
      knownCount > 0
        ? knownCount
        : this->collectSlipSpringPartnerCandidates(end, neighbours, candidates);
    // the other end is a candidate itself, up to rounding at the shell surface
    return 1.0 / static_cast<double>(std::max(1, count));
  };
  return weightOfEnd(atomA, numCandidatesOfA) + weightOfEnd(atomB, 0);
}

double
DPDSimulator::railProposalRatio(const size_t from, const size_t to) const
{
  if (!this->isSlipSpringAnchorCandidate(from)) {
    // the slip-spring leaves a bead that became a branch point, which is not
    // meant to be reversible
    return 1.0;
  }
  return static_cast<double>(this->numRailOutcomes(from)) /
         static_cast<double>(this->numRailOutcomes(to));
}

int
DPDSimulator::collectSlipSpringPartnerCandidates(
  const size_t centerAtom,
  Eigen::ArrayXi& neighbours,
  std::vector<size_t>& candidates)
{
  const Eigen::Index centerEigen = static_cast<Eigen::Index>(centerAtom);
  const double lowCutoffSq = this->lowCutoff * this->lowCutoff;
  const double highCutoffSq = this->highCutoff * this->highCutoff;
  int numCandidates = 0;
  const int numNeighs = this->neighbourlist.getIndicesCloseToCoordinates(
    neighbours,
    this->coordinates.segment<3>(3 * centerEigen),
    this->highCutoff);
  RUNTIME_EXP_IFN(numNeighs <= neighbours.size(),
                  "Neighbourlist does not act as it should.");
  for (Eigen::Index j = 0; j < numNeighs; ++j) {
    RUNTIME_EXP_IFN(neighbours[j] >= 0 && neighbours[j] < this->numAtoms,
                    "Neighbourlist seems inconsequent.");
    const size_t neighAtom = static_cast<size_t>(neighbours[j]);
    const Eigen::Index neighEigen = static_cast<Eigen::Index>(neighAtom);
    if (neighAtom == centerAtom ||
        !this->isSlipSpringAnchorCandidate(neighAtom)) {
      continue;
    }
    Eigen::Vector3d distance = this->coordinates.segment<3>(3 * centerEigen) -
                               this->coordinates.segment<3>(3 * neighEigen);
    this->box.handlePBC(distance);
    const double distSq = distance.squaredNorm();
    if (distSq > lowCutoffSq && distSq <= highCutoffSq) {
      if (numCandidates < static_cast<int>(candidates.size())) {
        candidates[static_cast<size_t>(numCandidates)] = neighAtom;
      } else {
        candidates.push_back(neighAtom);
      }
      numCandidates += 1;
    }
  }
  return numCandidates;
}

const std::vector<size_t>&
DPDSimulator::getAnchorCandidates()
{
  if (!this->anchorCandidatesValid) {
    this->anchorCandidates.clear();
    for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
      if (this->isSlipSpringAnchorCandidate(i)) {
        this->anchorCandidates.push_back(i);
      }
    }
    this->anchorCandidatesValid = true;
  }
  return this->anchorCandidates;
}

/**
 * @brief Randomly add new slip-springs
 *
 * @param num
 * @param bondType
 * @return int
 */
int
DPDSimulator::createSlipSprings(const int num, const int bondType)
{
  INVALIDARG_EXP_IFN(num >= 0,
                     "Number of slip-springs to create must be non-negative.");
  INVALIDARG_EXP_IFN(bondType >= 0, "Bond type must be non-negative.");
  if (num == 0 || this->numAtoms == 0) {
    return 0;
  }
  this->ensureNeighbourListCurrent();
  const int effectiveBondType =
    bondType == 0 ? this->slipspringBondType : bondType;
  int createdLastIteration = 100;
  int totalCreated = 0;
  std::vector<size_t> candidates;
  candidates.reserve(5);

  std::vector<size_t> slipSpringFrom;
  slipSpringFrom.reserve(static_cast<size_t>(num));
  std::vector<size_t> slipSpringTo;
  slipSpringTo.reserve(static_cast<size_t>(num));

  // randomly permute the atoms to start the search with
  // we do this over just randomly selecting an index
  // in order to reduce the probability of finding the same start twice
  std::vector<size_t> sourceIds = this->getAnchorCandidates();
  if (sourceIds.empty()) {
    return 0;
  }

  // search for neighbours that are eligible
  Eigen::ArrayXi neighbours = Eigen::ArrayXi(16);
  while (createdLastIteration > 0 && totalCreated < num) {
    createdLastIteration = 0;
    std::ranges::shuffle(sourceIds, this->e2);
    for (const size_t i : sourceIds) {
      const int numCandidates =
        this->collectSlipSpringPartnerCandidates(i, neighbours, candidates);
      if (numCandidates == 0) {
        continue;
      }
      std::uniform_int_distribution<int> dist(0, numCandidates - 1);
      const int candidateIndex = dist(this->e2);
      // found a candidate to create a slip-spring to
      slipSpringFrom.push_back(i);
      slipSpringTo.push_back(candidates[static_cast<size_t>(candidateIndex)]);
      totalCreated += 1;
      createdLastIteration += 1;
      if (totalCreated >= num) {
        break;
      }
    }
  }

  this->addSlipSprings(slipSpringFrom, slipSpringTo, effectiveBondType);
  return totalCreated;
}

/**
 * @brief Add slip-springs according to the specification
 *
 * @param partnerA
 * @param partnerB
 * @param bondType
 */
void
DPDSimulator::addSlipSprings(const std::vector<size_t>& partnerA,
                             const std::vector<size_t>& partnerB,
                             const int bondType)
{
  INVALIDARG_EXP_IFN(partnerA.size() == partnerB.size(),
                     "Require same size A & B");
  for (size_t i = 0; i < partnerA.size(); ++i) {
    INVALIDINDEX_EXP_IFN(partnerA[i] < static_cast<size_t>(this->numAtoms),
                         "Invalid partner id");
    INVALIDINDEX_EXP_IFN(partnerB[i] < static_cast<size_t>(this->numAtoms),
                         "Invalid partner id");
  }
  const Eigen::Index sizeBefore =
    static_cast<Eigen::Index>(this->numBonds) +
    static_cast<Eigen::Index>(this->numSlipSprings);
  const Eigen::Index numNew = static_cast<Eigen::Index>(partnerA.size());
  // half-edges are indexed with 32 bits
  INVALIDARG_EXP_IFN(sizeBefore + numNew <= std::numeric_limits<int>::max() / 2,
                     "Too many bonds for the DPDSimulator.");
  const size_t oldSlipU = static_cast<size_t>(this->numSlipSprings);
  const size_t newSlipU = oldSlipU + partnerA.size();

  this->changeBonds(BondRange::SLIP_SPRINGS, [&]() {
    this->resizeBondArrays(sizeBefore + numNew);
    this->resizeSlipSpringArrays(newSlipU);

    for (Eigen::Index idx = 0; idx < numNew; ++idx) {
      const Eigen::Index i = sizeBefore + idx;
      const size_t s = oldSlipU + static_cast<size_t>(idx);
      const size_t pA = partnerA[static_cast<size_t>(idx)];
      const size_t pB = partnerB[static_cast<size_t>(idx)];
      this->bondPartnersA[i] = static_cast<int>(pA);
      this->bondPartnersB[i] = static_cast<int>(pB);
      this->bondTypes[i] = bondType;
      this->linkSlipHalfEdge(pA, static_cast<int32_t>(2 * s));
      this->linkSlipHalfEdge(pB, static_cast<int32_t>(2 * s + 1));
      this->resetBondOffset(static_cast<int>(i));
      this->resetSlipSpringActivity(pA);
      if (pB != pA) {
        this->resetSlipSpringActivity(pB);
      }
    }

    this->numSlipSprings += static_cast<int>(partnerA.size());
    this->metalSlipSpringTopologyDirty = true;
  });
}

/**
 * @brief Move slip-springs that are at ends to new ends
 *
 * @param kbT
 * @return int
 */
int
DPDSimulator::relocateSlipSprings(const double kbT)
{
  INVALIDARG_EXP_IFN(kbT >= 0.0, "Thermal energy kbT must be non-negative.");
  int nAccept = 0;
  this->changeBonds(BondRange::SLIP_SPRINGS,
                    [&]() { nAccept = this->relocateSlipSpringsImpl(kbT); });
  return nAccept;
}

int
DPDSimulator::relocateSlipSpringsImpl(const double kbT)
{
  if (this->chainEndIndices.empty() || this->numSlipSprings == 0) {
    return 0;
  }
  this->ensureNeighbourListCurrent();
  int nAccept = 0;
  std::vector<size_t> candidates;
  Eigen::ArrayXi neighbours = Eigen::ArrayXi(12);
  std::uniform_int_distribution<size_t> chainendDist(
    0, this->chainEndIndices.size() - 1);
  for (size_t springIdx = static_cast<size_t>(this->numBonds);
       springIdx < static_cast<size_t>(this->numBonds + this->numSlipSprings);
       ++springIdx) {
    const Eigen::Index springEigenIdx = static_cast<Eigen::Index>(springIdx);
    const size_t partnerA =
      static_cast<size_t>(this->bondPartnersA[springEigenIdx]);
    const size_t partnerB =
      static_cast<size_t>(this->bondPartnersB[springEigenIdx]);
    const bool hasTargetEnd =
      this->isRelocationTarget(partnerA) || this->isRelocationTarget(partnerB);
    if (!hasTargetEnd &&
        // always relocate from crosslinkers away, e.g. in case the
        // crosslink has gained an additional bond and is no longer a
        // relocation target.
        // consequently, we are inconsistent for crosslinkers with f = 2
        !(this->atomTypes[partnerA] == this->crossLinkerType ||
          this->atomTypes[partnerB] == this->crossLinkerType)) {
      continue;
    }

    const size_t candidateIndex = this->chainEndIndices[chainendDist(this->e2)];
    const Eigen::Index candidateEigenIdx =
      static_cast<Eigen::Index>(candidateIndex);
    assert(this->isSlipSpringAnchorCandidate(candidateIndex));

    const int numCandidates = this->collectSlipSpringPartnerCandidates(
      candidateIndex, neighbours, candidates);
    if (numCandidates == 0) {
      continue;
    }
    std::uniform_int_distribution<int> candidateDist(0, numCandidates - 1);
    const size_t candidatePartnerIndex =
      candidates[static_cast<size_t>(candidateDist(this->e2))];

    // compute the Metropolis criterion using the unwrapped PBC bond vector
    const Eigen::Vector3d bondDistanceNow =
      this->computeBondDistance(static_cast<int>(springIdx));
    const double bondEnergyNow = 0.5 * this->k * bondDistanceNow.squaredNorm();
    // for the new slip-spring, we cannot rely on bond box offsets:
    // it is a freshly formed minimum-image slip-spring
    Eigen::Vector3d bondDistanceNew =
      this->coordinates.segment<3>(
        static_cast<Eigen::Index>(candidatePartnerIndex * 3)) -
      this->coordinates.segment<3>(candidateEigenIdx * 3);
    this->box.handlePBC(bondDistanceNew);
    const double bondEnergyNew = 0.5 * this->k * bondDistanceNew.squaredNorm();

    double proposalRatio = 1.0;
    // slip-springs on crosslinked beads are to be moved away for good, for
    // which there is no reverse move
    if (this->slipSpringRelocationAcceptance ==
          SlipSpringRelocationAcceptance::METROPOLIS_HASTINGS &&
        hasTargetEnd && this->isSlipSpringAnchorCandidate(partnerA) &&
        this->isSlipSpringAnchorCandidate(partnerB)) {
      if (bondDistanceNow.norm() <= this->lowCutoff ||
          !this->isWithinCaptureRadius(bondDistanceNow)) {
        continue;
      }
      proposalRatio = this->relocationProposalWeight(
                        partnerA, partnerB, neighbours, candidates) /
                      this->relocationProposalWeight(candidateIndex,
                                                     candidatePartnerIndex,
                                                     neighbours,
                                                     candidates,
                                                     numCandidates);
    }
    if (this->acceptMetropolisMove(
          bondEnergyNew - bondEnergyNow, kbT, proposalRatio)) {
      this->setSlipSpringPartners(
        springIdx, candidateIndex, candidatePartnerIndex, nullptr);
      nAccept++;
      RUNTIME_EXP_IFN(
        this->computeBondLength(static_cast<int>(springIdx)) <=
          this->highCutoff + 1e-10,
        "By relocation, newly created bonds should not be too long.");
    }
  }
  return nAccept;
}

/**
 * @brief Perform Monte Carlo slip-spring shift moves along polymer chains
 *
 * @param kbT
 * @return int
 */
int
DPDSimulator::shiftSlipSprings(const double kbT)
{
  INVALIDARG_EXP_IFN(kbT >= 0.0, "Thermal energy kbT must be non-negative.");
  int nAccept = 0;
  this->changeBonds(BondRange::SLIP_SPRINGS,
                    [&]() { nAccept = this->shiftSlipSpringsImpl(kbT); });
  return nAccept;
}

int
DPDSimulator::shiftSlipSpringsImpl(const double kbT)
{
  if (this->numSlipSprings == 0 || this->numAtoms == 0) {
    return 0;
  }
  this->ensureNeighbourListCurrent();
  int n_accept = 0;
  std::vector<size_t> candidates;
  Eigen::ArrayXi neighbours = Eigen::ArrayXi(12);

  for (size_t springIdx = static_cast<size_t>(this->numBonds);
       springIdx < static_cast<size_t>(this->numBonds + this->numSlipSprings);
       ++springIdx) {
    const Eigen::Index springEigenIdx = static_cast<Eigen::Index>(springIdx);
    const size_t prevPartnerA =
      static_cast<size_t>(this->bondPartnersA[springEigenIdx]);
    const size_t prevPartnerB =
      static_cast<size_t>(this->bondPartnersB[springEigenIdx]);
    const Eigen::Vector3d prevOffset =
      this->bondBoxOffsets.segment<3>(3 * springEigenIdx);

    int springAccepts = 0;
    if (this->shiftOneAtATime) {
      springAccepts += static_cast<int>(
        this->attemptSlipSpringShift(springIdx, prevPartnerA, kbT));
      if (this->bondPartnersA[springEigenIdx] !=
          this->bondPartnersB[springEigenIdx]) {
        const size_t currentPartnerB =
          static_cast<size_t>(this->bondPartnersB[springEigenIdx]);
        springAccepts += static_cast<int>(
          this->attemptSlipSpringShift(springIdx, currentPartnerB, kbT));
      }
    } else {
      springAccepts +=
        static_cast<int>(this->attemptSlipSpringShift(springIdx, kbT));
    }

    if (this->bondPartnersA[springEigenIdx] ==
        this->bondPartnersB[springEigenIdx]) {
      // Spring collapsed onto a single bead (only with RELOCATE_RANDOMLY, as
      // REJECT refuses such proposals): re-create it between a random pair
      const std::vector<size_t>& anchors = this->getAnchorCandidates();
      const auto tryRelocateAt = [&](const size_t firstPartner) -> bool {
        const int numCandidates = this->collectSlipSpringPartnerCandidates(
          firstPartner, neighbours, candidates);
        if (numCandidates == 0) {
          return false;
        }
        std::uniform_int_distribution<int> candidateDist(0, numCandidates - 1);
        const size_t secondPartner =
          candidates[static_cast<size_t>(candidateDist(this->e2))];
        this->setSlipSpringPartners(
          springIdx, firstPartner, secondPartner, nullptr);
        RUNTIME_EXP_IFN(
          this->computeBondLength(static_cast<int>(springIdx)) <=
            this->highCutoff + 1e-10,
          "By shifting, newly created bonds should not be too long.");
        return true;
      };

      bool relocated = false;
      if (!anchors.empty()) {
        std::uniform_int_distribution<size_t> idxDist(0, anchors.size() - 1);
        constexpr size_t maxRandomProbes = 16;
        for (size_t probe = 0; probe < maxRandomProbes && !relocated; ++probe) {
          relocated = tryRelocateAt(anchors[idxDist(this->e2)]);
        }
        const size_t startIdx = idxDist(this->e2);
        for (size_t offset = 0; offset < anchors.size() && !relocated;
             ++offset) {
          relocated =
            tryRelocateAt(anchors[(startIdx + offset) % anchors.size()]);
        }
      }
      if (!relocated) {
        // No eligible pair exists within (lowCutoff, highCutoff]: revert move
        // so the slip-spring never remains as an invalid self-loop.
        this->setSlipSpringPartners(
          springIdx, prevPartnerA, prevPartnerB, &prevOffset);
        springAccepts = 0;
      }
    }
    n_accept += springAccepts;
  }
  return n_accept;
}

std::optional<DPDSimulator::RailStep>
DPDSimulator::proposeRailStep(const size_t partner)
{
  const std::span<const uint32_t> rails = this->slipSpringRailsOf(partner);
  if (rails.empty()) {
    // e.g. an end on a free bead (only possible for slip-springs passed in with
    // the universe) has no chain to move along
    return std::nullopt;
  }
  std::uniform_int_distribution<int> dist(
    0, static_cast<int>(this->numRailOutcomes(partner)) - 1);
  const size_t railIdx = static_cast<size_t>(dist(this->e2));
  if (railIdx >= rails.size()) {
    return std::nullopt;
  }
  return this->computeRailStep(partner, rails[railIdx]);
}

std::span<const uint32_t>
DPDSimulator::slipSpringRailsOf(const size_t atomIdx) const
{
  const std::span<const uint32_t> bonds = this->covalentBondsOf(atomIdx);
  if (this->slipSpringCrosslinkHandling ==
      SlipSpringCrosslinkHandling::EXCLUDE_BRANCH_POINTS) {
    return bonds;
  }
  // the bond indices are ascending, i.e., the formed bonds are the last ones
  const auto firstFormed = std::ranges::lower_bound(
    bonds, static_cast<uint32_t>(this->numInitialBonds));
  return bonds.first(static_cast<size_t>(firstFormed - bonds.begin()));
}

DPDSimulator::RailStep
DPDSimulator::computeRailStep(const size_t partner,
                              const uint32_t railBond) const
{
  const Eigen::Index bond = static_cast<Eigen::Index>(railBond);
  const bool isFirst = this->bondPartnersA[bond] == static_cast<int>(partner);
  RailStep step;
  step.newPartner = this->otherBondEnd(bond, partner);
  step.deltaOffset =
    (isFirst ? 1.0 : -1.0) * this->bondBoxOffsets.segment<3>(3 * bond);
  step.deltaR =
    (this->coordinates.segment<3>(static_cast<Eigen::Index>(step.newPartner) *
                                  3) -
     this->coordinates.segment<3>(static_cast<Eigen::Index>(partner) * 3)) +
    step.deltaOffset;
  return step;
}

Eigen::Vector3d
DPDSimulator::vectorAfterStep(const Eigen::Vector3d& vectorNow,
                              const bool moveFirstEnd,
                              const RailStep& step) const
{
  Eigen::Vector3d vectorNew =
    vectorNow + (moveFirstEnd ? -1.0 : 1.0) * step.deltaR;
  if (this->assumeBoxLargeEnough) {
    this->box.handlePBC(vectorNew);
  }
  return vectorNew;
}

void
DPDSimulator::applyRailStep(const size_t springIdx,
                            const bool moveFirstEnd,
                            const RailStep& step)
{
  const Eigen::Index springEigenIdx = static_cast<Eigen::Index>(springIdx);
#ifndef NDEBUG
  const Eigen::Vector3d expectedVector = this->vectorAfterStep(
    this->computeBondDistance(static_cast<int>(springIdx)), moveFirstEnd, step);
#endif
  const size_t partnerA =
    static_cast<size_t>(this->bondPartnersA[springEigenIdx]);
  const size_t partnerB =
    static_cast<size_t>(this->bondPartnersB[springEigenIdx]);
  const Eigen::Vector3d newOffset =
    this->bondBoxOffsets.segment<3>(3 * springEigenIdx) +
    (moveFirstEnd ? -1.0 : 1.0) * step.deltaOffset;
  this->setSlipSpringPartners(springIdx,
                              moveFirstEnd ? step.newPartner : partnerA,
                              moveFirstEnd ? partnerB : step.newPartner,
                              &newOffset);
#ifndef NDEBUG
  assert(
    (this->computeBondDistance(static_cast<int>(springIdx)) - expectedVector)
      .cwiseAbs()
      .maxCoeff() < 1e-10);
#endif
}

bool
DPDSimulator::isWithinCaptureRadius(const Eigen::Vector3d& bondVector) const
{
  const double lengthSq = bondVector.squaredNorm();
  Eigen::Vector3d minimumImage = bondVector;
  this->box.handlePBC(minimumImage);
  return lengthSq <= this->highCutoff * this->highCutoff &&
         lengthSq <= minimumImage.squaredNorm() * (1.0 + 1e-9);
}

long int
DPDSimulator::runSlipSpringKinetics(const long int nSteps, const double kbT)
{
  INVALIDARG_EXP_IFN(nSteps >= 0, "Number of steps must be non-negative.");
  INVALIDARG_EXP_IFN(kbT >= 0.0, "Thermal energy kbT must be non-negative.");
  SlipSpringKineticsCounts counts;
  this->changeBonds(BondRange::SLIP_SPRINGS, [&]() {
    counts = this->runSlipSpringKineticsImpl(nSteps, kbT);
  });
  return counts.hops;
}

DPDSimulator::SlipSpringKineticsCounts
DPDSimulator::runSlipSpringKineticsImpl(const long int nSteps, const double kbT)
{
  SlipSpringKineticsCounts counts;
  for (long int step = 0; step < nSteps; ++step) {
    for (int s = 0; s < this->numSlipSprings; ++s) {
      const size_t springIdx = static_cast<size_t>(this->numBonds + s);
      for (const bool moveFirstEnd : { true, false }) {
        counts.hops += static_cast<long int>(
          this->attemptGlauberHop(springIdx, moveFirstEnd, kbT));
      }
    }
    // Creating first would expose new slip-springs to the destruction right
    // away, i.e., reduce their number by a factor of 1 - p0
    this->destroySlipSpringsAtChainEnds();
    counts.created += this->createSlipSpringsAtChainEnds(kbT);
  }
  return counts;
}

bool
DPDSimulator::attemptGlauberHop(const size_t springIdx,
                                const bool moveFirstEnd,
                                const double kbT)
{
  const Eigen::Index springEigenIdx = static_cast<Eigen::Index>(springIdx);
  const size_t movedPartner =
    static_cast<size_t>(moveFirstEnd ? this->bondPartnersA[springEigenIdx]
                                     : this->bondPartnersB[springEigenIdx]);
  const std::span<const uint32_t> rails = this->slipSpringRailsOf(movedPartner);
  double remaining = this->uniform_rand_between_0_1(this->e2);
  // most ends stay, whatever the energies are
  if (remaining >= 2.0 * this->slipSpringHopProbability *
                     static_cast<double>(rails.size())) {
    return false;
  }

  const Eigen::Vector3d vectorNow =
    this->computeBondVector(this->coordinates, springEigenIdx);
  for (const uint32_t railBond : rails) {
    const RailStep step = this->computeRailStep(movedPartner, railBond);
    if (!this->isSlipSpringAnchorCandidate(step.newPartner)) {
      continue;
    }
    const double deltaEnergy =
      0.5 * this->k *
      (this->vectorAfterStep(vectorNow, moveFirstEnd, step).squaredNorm() -
       vectorNow.squaredNorm());
    // also valid for k_B T = 0
    const double hopProbability =
      this->slipSpringHopProbability *
      (deltaEnergy == 0.0 ? 1.0 : 1.0 - std::tanh(0.5 * deltaEnergy / kbT));
    if (remaining < hopProbability) {
      this->applyRailStep(springIdx, moveFirstEnd, step);
      return true;
    }
    remaining -= hopProbability;
  }
  return false;
}

void
DPDSimulator::removeSlipSpring(const int slipSpringIdx)
{
  const auto partnersOf = [this](const int s) {
    const Eigen::Index bond = static_cast<Eigen::Index>(this->numBonds + s);
    return std::array<size_t, 2>{
      static_cast<size_t>(this->bondPartnersA[bond]),
      static_cast<size_t>(this->bondPartnersB[bond])
    };
  };
  const auto unlink = [&](const int s) {
    const std::array<size_t, 2> partners = partnersOf(s);
    this->unlinkSlipHalfEdge(partners[0], static_cast<int32_t>(2 * s));
    this->unlinkSlipHalfEdge(partners[1], static_cast<int32_t>(2 * s + 1));
  };

  const int last = this->numSlipSprings - 1;
  const std::array<size_t, 2> removed = partnersOf(slipSpringIdx);
  const std::array<size_t, 2> moved = partnersOf(last);
  unlink(slipSpringIdx);
  if (slipSpringIdx != last) {
    unlink(last);
    const Eigen::Index to =
      static_cast<Eigen::Index>(this->numBonds + slipSpringIdx);
    const Eigen::Index from = static_cast<Eigen::Index>(this->numBonds + last);
    this->bondPartnersA[to] = this->bondPartnersA[from];
    this->bondPartnersB[to] = this->bondPartnersB[from];
    this->bondTypes[to] = this->bondTypes[from];
    this->bondBoxOffsets.segment<3>(3 * to) =
      this->bondBoxOffsets.segment<3>(3 * from);
    this->linkSlipHalfEdge(moved[0], static_cast<int32_t>(2 * slipSpringIdx));
    this->linkSlipHalfEdge(moved[1],
                           static_cast<int32_t>(2 * slipSpringIdx + 1));
  }
  this->numSlipSprings -= 1;
  for (const size_t atomIdx : { removed[0], removed[1], moved[0], moved[1] }) {
    this->resetSlipSpringActivity(atomIdx);
  }
}

void
DPDSimulator::destroySlipSpringsAtChainEnds()
{
  const int numBefore = this->numSlipSprings;
  // backwards, as the last slip-spring takes the place of a removed one
  for (int s = numBefore - 1; s >= 0; --s) {
    const Eigen::Index bond = static_cast<Eigen::Index>(this->numBonds + s);
    const int numEnds = static_cast<int>(this->isRelocationTarget(
                          static_cast<size_t>(this->bondPartnersA[bond]))) +
                        static_cast<int>(this->isRelocationTarget(
                          static_cast<size_t>(this->bondPartnersB[bond])));
    // only what can be created may be destroyed, for detailed balance
    if (numEnds > 0 &&
        this->uniform_rand_between_0_1(this->e2) <
          static_cast<double>(numEnds) * this->slipSpringHopProbability &&
        this->isWithinCaptureRadius(
          this->computeBondVector(this->coordinates, bond))) {
      this->removeSlipSpring(s);
    }
  }
  if (this->numSlipSprings == numBefore) {
    return;
  }

  this->resizeBondArrays(
    static_cast<Eigen::Index>(this->numBonds + this->numSlipSprings));
  this->resizeSlipSpringArrays(static_cast<size_t>(this->numSlipSprings));
  this->metalSlipSpringTopologyDirty = true;
}

int
DPDSimulator::createSlipSpringsAtChainEnds(const double kbT)
{
  if (this->slipSpringFugacity <= 0.0) {
    return 0;
  }
  this->ensureNeighbourListCurrent();
  // Each ordered pair of a chain end and an admissible bead (also the chain end
  // itself) within the capture radius is created with the rate
  // 2 p0 z exp(-U / k_B T). Hence, draw the number of trials for all beads in
  // the surrounding buckets, and accept with the Boltzmann factor.
  const double trialRate =
    2.0 * this->slipSpringHopProbability * this->slipSpringFugacity;
  const double captureRadiusSq = this->highCutoff * this->highCutoff;
  std::vector<size_t> partnersA;
  std::vector<size_t> partnersB;
  Eigen::ArrayXi neighbours = Eigen::ArrayXi(16);
  for (const size_t chainEnd : this->chainEndIndices) {
    const Eigen::Vector3d endCoordinates =
      this->coordinates.segment<3>(3 * static_cast<Eigen::Index>(chainEnd));
    const int numNeighbours =
      this->neighbourlist.countIndicesCloseToCoordinates(endCoordinates,
                                                         this->highCutoff);
    std::poisson_distribution<int> numTrialsDist(
      trialRate * static_cast<double>(numNeighbours));
    const int numTrials = numTrialsDist(this->e2);
    if (numTrials == 0) {
      continue;
    }
    this->neighbourlist.getIndicesCloseToCoordinates(
      neighbours, endCoordinates, this->highCutoff);
    for (int trial = 0; trial < numTrials; ++trial) {
      std::uniform_int_distribution<int> neighbourDist(0, numNeighbours - 1);
      const size_t partner =
        static_cast<size_t>(neighbours[neighbourDist(this->e2)]);
      if (!this->isSlipSpringAnchorCandidate(partner)) {
        continue;
      }
      Eigen::Vector3d distance =
        this->coordinates.segment<3>(3 * static_cast<Eigen::Index>(partner)) -
        endCoordinates;
      this->box.handlePBC(distance);
      const double distanceSq = distance.squaredNorm();
      if (distanceSq <= captureRadiusSq &&
          this->acceptMetropolisMove(0.5 * this->k * distanceSq, kbT)) {
        partnersA.push_back(chainEnd);
        partnersB.push_back(partner);
      }
    }
  }
  if (!partnersA.empty()) {
    this->addSlipSprings(partnersA, partnersB, this->slipspringBondType);
  }
  return static_cast<int>(partnersA.size());
}

bool
DPDSimulator::attemptSlipSpringShift(const size_t springIdx, const double kbT)
{
  INVALIDARG_EXP_IFN(kbT >= 0.0, "Thermal energy kbT must be non-negative.");
  const Eigen::Index springEigenIdx = static_cast<Eigen::Index>(springIdx);
  const size_t partnerA =
    static_cast<size_t>(this->bondPartnersA[springEigenIdx]);
  const size_t partnerB =
    static_cast<size_t>(this->bondPartnersB[springEigenIdx]);

  const std::optional<RailStep> stepA = this->proposeRailStep(partnerA);
  if (!stepA) {
    return false;
  }
  const std::optional<RailStep> stepB = this->proposeRailStep(partnerB);
  if (!stepB) {
    return false;
  }
  const size_t newPartnerA = stepA->newPartner;
  const size_t newPartnerB = stepB->newPartner;

  if (!this->isSlipSpringAnchorCandidate(newPartnerA) ||
      !this->isSlipSpringAnchorCandidate(newPartnerB) ||
      (newPartnerA == newPartnerB && this->slipSpringCollapseHandling ==
                                       SlipSpringCollapseHandling::REJECT)) {
    return false;
  }

  const Eigen::Vector3d bondDistanceNow =
    this->computeBondDistance(static_cast<int>(springIdx));
  const double bondEnergyNow = 0.5 * this->k * bondDistanceNow.squaredNorm();
  Eigen::Vector3d bondDistanceNew =
    bondDistanceNow - stepA->deltaR + stepB->deltaR;
  if (this->assumeBoxLargeEnough) {
    this->box.handlePBC(bondDistanceNew);
  }
  const double bondEnergyNew = 0.5 * this->k * bondDistanceNew.squaredNorm();
  const bool accept = this->acceptMetropolisMove(
    bondEnergyNew - bondEnergyNow,
    kbT,
    this->railProposalRatio(partnerA, newPartnerA) *
      this->railProposalRatio(partnerB, newPartnerB));
  if (accept) {
    const Eigen::Vector3d newOffset =
      this->bondBoxOffsets.segment<3>(3 * springEigenIdx) - stepA->deltaOffset +
      stepB->deltaOffset;
    this->setSlipSpringPartners(
      springIdx, newPartnerA, newPartnerB, &newOffset);
#ifndef NDEBUG
    assert(
      (this->computeBondDistance(static_cast<int>(springIdx)) - bondDistanceNew)
        .cwiseAbs()
        .maxCoeff() < 1e-10);
#endif
  }
  return accept;
}

bool
DPDSimulator::attemptSlipSpringShift(const size_t springIdx,
                                     const size_t endToShift,
                                     const double kbT)
{
  INVALIDARG_EXP_IFN(kbT >= 0.0, "Thermal energy kbT must be non-negative.");
  const Eigen::Index springEigenIdx = static_cast<Eigen::Index>(springIdx);
  INVALIDARG_EXP_IFN(
    this->bondPartnersA[springEigenIdx] == static_cast<int>(endToShift) ||
      this->bondPartnersB[springEigenIdx] == static_cast<int>(endToShift),
    "This spring and its partners do not match, cannot attempt shift.");
  const bool shiftEndIsFirst =
    this->bondPartnersA[springEigenIdx] == static_cast<int>(endToShift);
  const std::optional<RailStep> step = this->proposeRailStep(endToShift);
  if (!step) {
    return false;
  }
  const int otherPartner = shiftEndIsFirst
                             ? this->bondPartnersB[springEigenIdx]
                             : this->bondPartnersA[springEigenIdx];
  if (!this->isSlipSpringAnchorCandidate(step->newPartner) ||
      (step->newPartner == static_cast<size_t>(otherPartner) &&
       this->slipSpringCollapseHandling ==
         SlipSpringCollapseHandling::REJECT)) {
    return false;
  }

  const Eigen::Vector3d bondDistanceNow =
    this->computeBondDistance(static_cast<int>(springIdx));
  const double bondEnergyNow = 0.5 * this->k * bondDistanceNow.squaredNorm();
  const Eigen::Vector3d bondDistanceNew =
    this->vectorAfterStep(bondDistanceNow, shiftEndIsFirst, *step);
  const double bondEnergyNew = 0.5 * this->k * bondDistanceNew.squaredNorm();
  const bool accept = this->acceptMetropolisMove(
    bondEnergyNew - bondEnergyNow,
    kbT,
    this->railProposalRatio(endToShift, step->newPartner));
  if (accept) {
    this->applyRailStep(springIdx, shiftEndIsFirst, *step);
  }
  return accept;
}

void
DPDSimulator::setSlipSpringPartners(const size_t springIdx,
                                    const size_t newPartnerA,
                                    const size_t newPartnerB,
                                    const Eigen::Vector3d* const explicitOffset)
{
  const Eigen::Index springEigenIdx = static_cast<Eigen::Index>(springIdx);
  INVALIDINDEX_EXP_IFN(springIdx >= static_cast<size_t>(this->numBonds) &&
                         springEigenIdx < this->bondPartnersA.size(),
                       "Cannot replace on a non-existing slip-spring.");
  INVALIDINDEX_EXP_IFN(newPartnerA < static_cast<size_t>(this->numAtoms),
                       "Cannot replace with a non-existing bead.");
  INVALIDINDEX_EXP_IFN(newPartnerB < static_cast<size_t>(this->numAtoms),
                       "Cannot replace with a non-existing bead.");
  const size_t oldPartnerA =
    static_cast<size_t>(this->bondPartnersA[springEigenIdx]);
  const size_t oldPartnerB =
    static_cast<size_t>(this->bondPartnersB[springEigenIdx]);

  // an end may stay on a crosslinker that gained bonds after the end got there
  const auto mayHoldEnd = [this](const size_t oldPartner,
                                 const size_t newPartner) {
    return newPartner == oldPartner ||
           this->atomTypes[newPartner] != this->crossLinkerType ||
           this->idxFunctionalities[static_cast<Eigen::Index>(newPartner)] <= 2;
  };
  INVALIDARG_EXP_IFN(mayHoldEnd(oldPartnerA, newPartnerA) &&
                       mayHoldEnd(oldPartnerB, newPartnerB),
                     "Cannot form slip-springs with crosslinkers.");

  if (oldPartnerA == newPartnerA && oldPartnerB == newPartnerB) {
    if (explicitOffset != nullptr) {
      this->bondBoxOffsets.segment<3>(3 * springEigenIdx) = *explicitOffset;
    } else {
      this->resetBondOffset(static_cast<int>(springIdx));
    }
    this->metalSlipSpringTopologyDirty = true;
    return;
  }

  const size_t s = springIdx - static_cast<size_t>(this->numBonds);
  const int32_t heA = static_cast<int32_t>(2 * s);
  const int32_t heB = static_cast<int32_t>(2 * s + 1);
  this->unlinkSlipHalfEdge(oldPartnerA, heA);
  this->unlinkSlipHalfEdge(oldPartnerB, heB);

  this->bondPartnersA[springEigenIdx] = static_cast<int>(newPartnerA);
  this->bondPartnersB[springEigenIdx] = static_cast<int>(newPartnerB);
  if (explicitOffset != nullptr) {
    this->bondBoxOffsets.segment<3>(3 * springEigenIdx) = *explicitOffset;
  } else {
    this->resetBondOffset(static_cast<int>(springIdx));
  }

  this->linkSlipHalfEdge(newPartnerA, heA);
  this->linkSlipHalfEdge(newPartnerB, heB);

  this->resetSlipSpringActivity(oldPartnerA);
  if (oldPartnerB != oldPartnerA) {
    this->resetSlipSpringActivity(oldPartnerB);
  }
  if (newPartnerA != oldPartnerA && newPartnerA != oldPartnerB) {
    this->resetSlipSpringActivity(newPartnerA);
  }
  if (newPartnerB != oldPartnerA && newPartnerB != oldPartnerB &&
      newPartnerB != newPartnerA) {
    this->resetSlipSpringActivity(newPartnerB);
  }
}

void
DPDSimulator::replaceSlipSpringPartner(const size_t springIdx,
                                       const size_t partnerBefore,
                                       const size_t partnerAfter)
{
  const Eigen::Index springEigenIdx = static_cast<Eigen::Index>(springIdx);
  INVALIDINDEX_EXP_IFN(springEigenIdx < this->bondPartnersA.size(),
                       "Cannot replace on a non-existing spring.");
  INVALIDARG_EXP_IFN(
    this->bondPartnersA[springEigenIdx] == static_cast<int>(partnerBefore) ||
      this->bondPartnersB[springEigenIdx] == static_cast<int>(partnerBefore),
    "This spring and its partners do not match.");
  if (partnerAfter == partnerBefore) {
    return;
  }
  if (this->bondPartnersA[springEigenIdx] == static_cast<int>(partnerBefore)) {
    this->setSlipSpringPartners(
      springIdx,
      partnerAfter,
      static_cast<size_t>(this->bondPartnersB[springEigenIdx]),
      nullptr);
  } else {
    this->setSlipSpringPartners(
      springIdx,
      static_cast<size_t>(this->bondPartnersA[springEigenIdx]),
      partnerAfter,
      nullptr);
  }
}

/**
 * @brief Convert the current structure to a Unvierse
 *
 * @return pylimer_tools::entities::Universe
 */
pylimer_tools::entities::Universe
DPDSimulator::getUniverse(const bool withSlipsprings) const
{
  pylimer_tools::entities::Universe result =
    pylimer_tools::entities::Universe(this->box);

  const size_t nAtomsU = static_cast<size_t>(this->numAtoms);
  std::vector<double> xs;
  xs.reserve(nAtomsU);
  std::vector<double> ys;
  ys.reserve(nAtomsU);
  std::vector<double> zs;
  zs.reserve(nAtomsU);
  std::vector<int> nxs;
  nxs.reserve(nAtomsU);
  std::vector<int> nys;
  nys.reserve(nAtomsU);
  std::vector<int> nzs;
  nzs.reserve(nAtomsU);
  std::vector<double> vxs;
  vxs.reserve(nAtomsU);
  std::vector<double> vys;
  vys.reserve(nAtomsU);
  std::vector<double> vzs;
  vzs.reserve(nAtomsU);

  for (Eigen::Index i = 0; i < 3 * static_cast<Eigen::Index>(this->numAtoms);
       i += 3) {
    const double ux = this->coordinates[i];
    const double uy = this->coordinates[i + 1];
    const double uz = this->coordinates[i + 2];
    double wx = 0.0;
    double wy = 0.0;
    double wz = 0.0;
    int nx = 0;
    int ny = 0;
    int nz = 0;
    this->box.wrapCoordinatesWithImageFlags(ux, uy, uz, wx, wy, wz, nx, ny, nz);
    xs.push_back(wx);
    ys.push_back(wy);
    zs.push_back(wz);
    nxs.push_back(nx);
    nys.push_back(ny);
    nzs.push_back(nz);
    vxs.push_back(this->currentVelocities[i]);
    vys.push_back(this->currentVelocities[i + 1]);
    vzs.push_back(this->currentVelocities[i + 2]);
  }

  const std::unordered_map<std::string, std::vector<double>> velocityData = {
    { "vx", std::move(vxs) }, { "vy", std::move(vys) }, { "vz", std::move(vzs) }
  };
  const std::vector<pylimer_tools::entities::AtomId> atomIdsToAdd(
    this->atomIds.begin(), this->atomIds.end());
  result.addAtoms(
    atomIdsToAdd, this->atomTypes, xs, ys, zs, nxs, nys, nzs, velocityData);

  const size_t numBondsToAdd = static_cast<size_t>(
    withSlipsprings ? (this->numBonds + this->numSlipSprings) : this->numBonds);
  std::vector<pylimer_tools::entities::AtomId> bondFrom;
  bondFrom.reserve(numBondsToAdd);
  std::vector<pylimer_tools::entities::AtomId> bondTo;
  bondTo.reserve(numBondsToAdd);
  std::vector<int> newBondTypes;
  newBondTypes.reserve(numBondsToAdd);

  for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(numBondsToAdd); ++i) {
    bondFrom.push_back(static_cast<pylimer_tools::entities::AtomId>(
      this->atomIds[static_cast<size_t>(this->bondPartnersA[i])]));
    bondTo.push_back(static_cast<pylimer_tools::entities::AtomId>(
      this->atomIds[static_cast<size_t>(this->bondPartnersB[i])]));
    newBondTypes.push_back(this->bondTypes[i]);
  }

  result.addBonds(numBondsToAdd, bondFrom, bondTo, newBondTypes, false, false);

  return result;
}

void
DPDSimulator::validateNeighbourlist(const double cutoff) const
{
  RUNTIME_EXP_IFN(this->neighbourlist.getNumBinnedCoordinates() ==
                    this->coordinates.size() / 3,
                  "Not all coordinates are represented.");
  RUNTIME_EXP_IFN(
    this->neighbourlist.checkIfCoordinatesAreCurrent(this->coordinates),
    "Apparently, the neighbourlist's coordinates were not reset properly.");
  // pre-allocate the neighbor indices array
  Eigen::ArrayXi neighbors = Eigen::ArrayXi(
    computeNeighborBufferCap(this->numAtoms, cutoff, this->box.getVolume()));
  std::vector<size_t> relevantNeighbors;
  std::vector<size_t> relevantPairs;

  // actually loop the atoms
  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    const Eigen::Index iEigen = static_cast<Eigen::Index>(i);
    const int numNeighbors = this->neighbourlist.getIndicesCloseToCoordinates(
      neighbors, this->coordinates.segment<3>(3 * iEigen), cutoff);
    const Eigen::ArrayXi neighbors2 =
      this->neighbourlist.getIndicesCloseToCoordinates(
        this->coordinates.segment<3>(3 * iEigen), cutoff);
    RUNTIME_EXP_IFN(
      (neighbors.head(numNeighbors) == neighbors2).all(),
      "Neighbors should be equal no matter the method, but apparently, "
      "they are not.");

    relevantNeighbors.clear();
    relevantPairs.clear();

    // neighbour-list
    for (Eigen::Index neigh_idx = 0; neigh_idx < numNeighbors; ++neigh_idx) {
      const size_t j = static_cast<size_t>(neighbors[neigh_idx]);
      if (j <= i) {
        continue;
      }
      const Eigen::Index jEigen = static_cast<Eigen::Index>(j);
      Eigen::Vector3d pairDistance = this->coordinates.segment<3>(3 * iEigen) -
                                     this->coordinates.segment<3>(3 * jEigen);
      this->box.handlePBC(pairDistance);
      const double rNorm = pairDistance.norm();
      if (rNorm >= cutoff || rNorm < 1e-12) {
        continue;
      }

      relevantNeighbors.push_back(j);
    }

    assert(relevantNeighbors.size() <= static_cast<size_t>(numNeighbors));

    // pairs
    for (size_t j = i + 1; j < static_cast<size_t>(this->numAtoms); ++j) {
      const Eigen::Index jEigen = static_cast<Eigen::Index>(j);
      Eigen::Vector3d pairDistance = this->coordinates.segment<3>(3 * iEigen) -
                                     this->coordinates.segment<3>(3 * jEigen);
      this->box.handlePBC(pairDistance);
      const double rNorm = pairDistance.norm();
      if (rNorm >= cutoff || rNorm < 1e-12) {
        continue;
      }

      relevantPairs.push_back(j);
      // bool found = false;
      // for (size_t k = 0; k < numNeighbors; ++k) {
      //   if (neighbors[k] == j) {
      //     found = true;
      //     break;
      //   }
      // }
      // RUNTIME_EXP_IFN(found,
      //                 "Did not find pair neighbour " + std::to_string(j)
      //                 +
      //                   " in list of neighbors of atom " +
      //                   std::to_string(i) + ".");
    }

    std::ranges::sort(relevantPairs);
    std::ranges::sort(relevantNeighbors);
    if (relevantPairs.size() > relevantNeighbors.size()) {
      std::cout << "Debugging neighbourlist. " << numNeighbors << std::endl;
      // debug why
      // find the difference
      std::vector<size_t> diff;
      std::ranges::set_difference(
        relevantPairs, relevantNeighbors, std::back_inserter(diff));
      assert(diff.size() >= (relevantPairs.size() - relevantNeighbors.size()));
      // figure out why not included
      for (const size_t diff_j : diff) {
        this->neighbourlist.validateWhyNotIncluded(
          this->coordinates.segment<3>(3 * iEigen),
          this->coordinates.segment<3>(3 * static_cast<Eigen::Index>(diff_j)),
          cutoff);
      }
    }

    RUNTIME_EXP_IFN(
      relevantPairs.size() == relevantNeighbors.size(),
      "Pairs and neighbours resulted in different sized partners: " +
        std::to_string(relevantPairs.size()) + " vs. " +
        std::to_string(relevantNeighbors.size()) + " for atom at idx " +
        std::to_string(i) + ". Pair's neighbours are: " +
        pylimer_tools::utils::join(
          relevantPairs.begin(), relevantPairs.end(), std::string(", ")) +
        ". NeighbourList's neighbours are: " +
        pylimer_tools::utils::join(relevantNeighbors.begin(),
                                   relevantNeighbors.end(),
                                   std::string(", ")) +
        ".");

    RUNTIME_EXP_IFN(relevantNeighbors == relevantPairs,
                    "Pairs and neighbours are not equal.");
  }
}

/**
 * @brief Validate just what we are currently debugging
 *
 */
void
DPDSimulator::validateDebugState()
{
}

Eigen::VectorXd
DPDSimulator::getBondLengths() const
{
  const Eigen::Index total = this->bondPartnersA.size();
  Eigen::VectorXd lengths(total);
  const int maxThreads = this->getNumOmpThreads();
#pragma omp parallel for schedule(static) if (total >= 4096 && maxThreads > 1) \
  num_threads(maxThreads)
  for (Eigen::Index i = 0; i < total; ++i) {
    lengths[i] = this->computeBondVector(this->coordinates, i).norm();
  }
  return lengths;
}

Eigen::VectorXd
DPDSimulator::getCoordinates() const
{
  assert(this->coordinates.size() == 3 * this->numAtoms);
  return this->coordinates;
}
Eigen::VectorXd
DPDSimulator::getVelocities() const
{
  return this->currentVelocities;
}

double
DPDSimulator::getTemperature() const
{
  if (this->metalHasAuthoritativeState) {
    return this->lastMetalTemperature;
  }
  return this->computeTemperature(this->currentVelocities);
}

/**
 * @brief Make sure all the structures obey the expected form
 *
 */
void
DPDSimulator::validateState() const
{
  // atoms
  RUNTIME_EXP_IFN(this->coordinates.size() == 3 * this->numAtoms,
                  "State violation: size of coordinates incorrect.");
  RUNTIME_EXP_IFN(this->idxFunctionalities.size() == this->numAtoms,
                  "State violation: size of functionalities incorrect.");
  RUNTIME_EXP_IFN(this->atomTypes.size() == static_cast<size_t>(this->numAtoms),
                  "State violation: size of atom types incorrect.");
  RUNTIME_EXP_IFN(this->atomIds.size() == static_cast<size_t>(this->numAtoms),
                  "State violation: size of atom ids incorrect.");
  RUNTIME_EXP_IFN(this->covalentBondOffsets.size() ==
                    static_cast<size_t>(this->numAtoms) + 1,
                  "State violation: covalentBondOffsets size incorrect.");
  RUNTIME_EXP_IFN(this->covalentBondOffsets[0] == 0,
                  "State violation: covalentBondOffsets[0] must be 0.");
  RUNTIME_EXP_IFN(
    this->covalentBondOffsets[static_cast<size_t>(this->numAtoms)] ==
      static_cast<uint32_t>(2 * this->numBonds),
    "State violation: covalentBondOffsets end mismatch.");
  RUNTIME_EXP_IFN(this->covalentBondIndices.size() ==
                    static_cast<size_t>(2 * this->numBonds),
                  "State violation: covalentBondIndices size incorrect.");
  RUNTIME_EXP_IFN(this->slipHead.size() == static_cast<size_t>(this->numAtoms),
                  "State violation: slipHead size incorrect.");
  RUNTIME_EXP_IFN(this->slipNext.size() ==
                    static_cast<size_t>(2 * this->numSlipSprings),
                  "State violation: slipNext size incorrect.");
  RUNTIME_EXP_IFN(this->slipPrev.size() ==
                    static_cast<size_t>(2 * this->numSlipSprings),
                  "State violation: slipPrev size incorrect.");

  size_t totalSlipHe = 0;
  const size_t maxSlipHe = static_cast<size_t>(2 * this->numSlipSprings);
  const size_t nCovU = static_cast<size_t>(this->numBonds);
  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    const Eigen::Index iEigen = static_cast<Eigen::Index>(i);
    const int atomInt = static_cast<int>(i);
    RUNTIME_EXP_IFN(this->covalentBondOffsets[i] <=
                      this->covalentBondOffsets[i + 1],
                    "State violation: covalentBondOffsets not monotonic.");
    const std::span<const uint32_t> covBonds = this->covalentBondsOf(i);
    RUNTIME_EXP_IFN(this->idxFunctionalities[iEigen] ==
                      static_cast<int>(covBonds.size()),
                    "State violation: inconsistent idx functionalities");
    RUNTIME_EXP_IFN(this->isRelocationTarget(i) ==
                      this->computeIsRelocationTarget(i),
                    "Relocation target status of bead " + std::to_string(i) +
                      " is out of date.");
    for (size_t j = 0; j < covBonds.size(); ++j) {
      RUNTIME_EXP_IFN(covBonds[j] < static_cast<uint32_t>(this->numBonds),
                      "Expect covalent bonds to come before slip springs.");
      if (j > 0) {
        RUNTIME_EXP_IFN(covBonds[j] > covBonds[j - 1],
                        "Require covalent bonds of atom to be sorted.");
      }
      const Eigen::Index bondEigen = static_cast<Eigen::Index>(covBonds[j]);
      RUNTIME_EXP_IFN(this->bondPartnersA[bondEigen] == atomInt ||
                        this->bondPartnersB[bondEigen] == atomInt,
                      "State violation: covalent CSR entry does not reference "
                      "atom " +
                        std::to_string(i) + ".");
    }

    int32_t prevHe = -1;
    for (int32_t he = this->slipHead[i]; he != -1;
         he = this->slipNext[static_cast<size_t>(he)]) {
      RUNTIME_EXP_IFN(
        he >= 0 && static_cast<size_t>(he) < maxSlipHe,
        "State violation: slip-spring half-edge index out of range.");
      RUNTIME_EXP_IFN(this->slipPrev[static_cast<size_t>(he)] == prevHe,
                      "State violation: slipPrev link mismatch.");
      RUNTIME_EXP_IFN(he > prevHe,
                      "State violation: slip-spring half-edges not strictly "
                      "ascending.");
      totalSlipHe += 1;
      RUNTIME_EXP_IFN(totalSlipHe <= maxSlipHe,
                      "State violation: cycle detected in slip-spring list.");
      const size_t s = static_cast<size_t>(he) / 2;
      const Eigen::Index bondEigen = static_cast<Eigen::Index>(nCovU + s);
      const int expectedAtom = (he % 2 == 0) ? this->bondPartnersA[bondEigen]
                                             : this->bondPartnersB[bondEigen];
      RUNTIME_EXP_IFN(expectedAtom == atomInt,
                      "State violation: slip-spring half-edge endpoint "
                      "mismatch.");
      prevHe = he;
    }
  }
  RUNTIME_EXP_IFN(totalSlipHe == maxSlipHe,
                  "State violation: visited slip-spring half-edge count "
                  "mismatch.");
  RUNTIME_EXP_IFN(this->chainEndPosition.size() ==
                    static_cast<size_t>(this->numAtoms),
                  "State violation: size of relocation targets incorrect.");
  RUNTIME_EXP_IFN(
    std::ranges::count_if(this->chainEndPosition,
                          [](const int32_t pos) { return pos >= 0; }) ==
      static_cast<std::ptrdiff_t>(this->chainEndIndices.size()),
    "Expect relocation targets to be equal to chain ends.");
  for (size_t pos = 0; pos < this->chainEndIndices.size(); ++pos) {
    const size_t i = this->chainEndIndices[pos];
    const Eigen::Index iEigen = static_cast<Eigen::Index>(i);
    RUNTIME_EXP_IFN(this->chainEndPosition[i] == static_cast<int32_t>(pos),
                    "Expect chain ends to be relocation targets.");
    RUNTIME_EXP_IFN(this->idxFunctionalities[iEigen] <= 1 ||
                      this->allowRelocationInNetwork,
                    "Expect chain ends to have a functionality of 1, have "
                    "relocation in network enabled");
  }
  // bonds
  RUNTIME_EXP_IFN(this->bondPartnersA.size() == this->bondPartnersB.size(),
                  "State violation: nr of bonds inconsistent.");
  RUNTIME_EXP_IFN(this->bondTypes.size() == this->bondPartnersA.size(),
                  "State violation: nr of bonds inconsistent.");
  RUNTIME_EXP_IFN(this->bondPartnersB.size() ==
                    this->numBonds + this->numSlipSprings,
                  "State violation: nr of bonds inconsistent.");
  RUNTIME_EXP_IFN(this->bondBoxOffsets.size() ==
                    (this->numBonds + this->numSlipSprings) * 3,
                  "State violation: nr of box bond offsets incorrect.");
  RUNTIME_EXP_IFN(this->slipSpringActive.size() ==
                    static_cast<size_t>(this->numSlipSprings),
                  "State violation: nr of slip-spring activities incorrect.");

  // slip-springs parallel to another bond are inactive
  std::unordered_set<size_t> partners;
  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    partners.clear();
    const int atomInt = static_cast<int>(i);
    for (const uint32_t bondIdx : this->covalentBondsOf(i)) {
      const Eigen::Index bondEigenIdx = static_cast<Eigen::Index>(bondIdx);
      const size_t atomPartnerIdx =
        static_cast<size_t>(this->bondPartnersA[bondEigenIdx] == atomInt
                              ? this->bondPartnersB[bondEigenIdx]
                              : this->bondPartnersA[bondEigenIdx]);
      partners.insert(atomPartnerIdx);
    }
    for (int32_t he = this->slipHead[i]; he != -1;
         he = this->slipNext[static_cast<size_t>(he)]) {
      const size_t s = static_cast<size_t>(he) / 2;
      const size_t bondIdx = nCovU + s;
      const Eigen::Index bondEigenIdx = static_cast<Eigen::Index>(bondIdx);
      const size_t atomPartnerIdx =
        static_cast<size_t>(this->bondPartnersA[bondEigenIdx] == atomInt
                              ? this->bondPartnersB[bondEigenIdx]
                              : this->bondPartnersA[bondEigenIdx]);
      const bool expectActive =
        this->slipSpringRedundancyHandling ==
          SlipSpringRedundancyHandling::FULL_FORCE ||
        (atomPartnerIdx != i && partners.insert(atomPartnerIdx).second);
      RUNTIME_EXP_IFN((this->slipSpringActive[s] != 0) == expectActive,
                      "Expected slip-spring " + std::to_string(s) + " to be " +
                        (expectActive ? "active" : "inactive") + ".");
    }
  }

  // internal structure
  RUNTIME_EXP_IFN((this->bondPartnersB.array() < this->numAtoms).all(),
                  "State violation: too large indices found (e.g. " +
                    std::to_string(this->bondPartnersB.maxCoeff()) + " for " +
                    std::to_string(this->numAtoms) + " atoms)");
  RUNTIME_EXP_IFN((this->bondPartnersA.array() < this->numAtoms).all(),
                  "State violation: too large indices found (e.g. " +
                    std::to_string(this->bondPartnersA.maxCoeff()) + " for " +
                    std::to_string(this->numAtoms) + " atoms)");
  RUNTIME_EXP_IFN(!(this->bondPartnersA.head(this->numBonds) ==
                    this->bondPartnersB.head(this->numBonds))
                     .any(),
                  "Bonds with oneself are not allowed.");
  // loop springs
  for (Eigen::Index i = 0; i < this->numBonds + this->numSlipSprings; ++i) {
    if (i < static_cast<Eigen::Index>(this->numBonds)) {
      const std::span<const uint32_t> covA =
        this->covalentBondsOf(static_cast<size_t>(this->bondPartnersA[i]));
      const std::span<const uint32_t> covB =
        this->covalentBondsOf(static_cast<size_t>(this->bondPartnersB[i]));
      RUNTIME_EXP_IFN(
        std::ranges::binary_search(covA, static_cast<uint32_t>(i)),
        "Reverse-link is incorrect. Covalent bond " + std::to_string(i) +
          " (of " + std::to_string(this->numBonds) +
          ") was not found in bonds of partner A, " +
          std::to_string(this->bondPartnersA[i]) + ".");
      RUNTIME_EXP_IFN(
        std::ranges::binary_search(covB, static_cast<uint32_t>(i)),
        "Reverse-link is incorrect. Covalent bond " + std::to_string(i) +
          " (of " + std::to_string(this->numBonds) +
          ") was not found in bonds of partner B, " +
          std::to_string(this->bondPartnersB[i]) + ".");
    }
    // the following check is incorrect, as crosslinkers may have
    // slip-springs for f < 2, and during crosslinking might have one while
    // being upgraded to f > 2
    // if (i >= this->numBonds) {
    //   RUNTIME_EXP_IFN(this->atomType[this->bondPartnersA[i]] !=
    //                     this->crossLinkerType,
    //                   "Expect slip-links to not involve crosslinkers");
    //   RUNTIME_EXP_IFN(this->atomType[this->bondPartnersB[i]] !=
    //                     this->crossLinkerType,
    //                   "Expect slip-links to not involve crosslinkers");
    // }
  }
}

}
