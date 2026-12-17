#include "./DPDSimulator.h"
#ifdef USE_METAL
#include "./MetalDPDBackend.h"
#endif
#include "../utils/PerformanceTimer.h"
#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"

#include <fstream>
#include <iostream>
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
  this->backend = newBackend;
}

DPDBackend
DPDSimulator::getEffectiveBackend() const
{
  if (this->backend == DPDBackend::AUTO) {
    // check the size first: probing Metal compiles all shader pipelines
    return (this->numAtoms >= kMetalAutoMinAtoms &&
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
                                               this->bondBoxOffsets);
    this->metalCovalentTopologyDirty = false;
  }
  if (this->metalSlipSpringTopologyDirty) {
    this->metalBackend->uploadSlipSprings(this->numAtoms,
                                          this->numBonds,
                                          this->numSlipSprings,
                                          this->bondPartnersA,
                                          this->bondPartnersB,
                                          this->bondBoxOffsets,
                                          this->bondDuplicationPenalty);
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
  if (!(this->neighbourlist.getBox() == this->box)) {
    this->neighbourlist.initialize(this->coordinates, this->box, 1.0);
  } else {
    this->neighbourlist.resetCoordinates(this->coordinates);
  }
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
    this->metalBackend->downloadCoordinatesOnly(this->coordinates, this->box);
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
  , universe(u)
{
  INVALIDARG_EXP_IFN(!is2D, "2D simulations are not supported yet.");
  this->is2D = is2D;
  this->assumeBoxLargeEnough = assumeBoxLargeEnough;
  this->reseedRandomness(seed);
  const double mean = 0.0;
  const double std = 1.0;
  const double a = mean - std::sqrt(3.) * std;
  const double b = mean + std::sqrt(3.) * std;
  this->uniform_rand_mean0std1 = std::uniform_real_distribution<double>(a, b);
  this->uniform_rand_between_0_1 =
    std::uniform_real_distribution<double>(0., 1.);

  // initialize the faster data structure
  this->box = u.getBox();
  this->coordinates = u.getUnwrappedVertexCoordinates(this->box);
  const pylimer_tools::entities::EdgeList edges = u.getEdges();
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

  this->neighbourlist.initialize(this->coordinates, this->box, 1.0);
  this->numAtoms = static_cast<int>(this->coordinates.size() / 3);
  this->idxFunctionalities = Eigen::ArrayXi::Zero(this->numAtoms);
  this->atomTypes = u.getPropertyValues<int>("type");
  const std::vector<pylimer_tools::entities::AtomId> rawAtomIds =
    u.getPropertyValues<pylimer_tools::entities::AtomId>("id");
  this->atomIds.assign(rawAtomIds.begin(), rawAtomIds.end());
  this->crossLinkerType = crossLinkerType;
  this->slipspringBondType = slipspringBondType;

  this->bondsOfIndex.reserve(static_cast<size_t>(this->numAtoms));
  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    std::vector<size_t> bonds;
    bonds.reserve(4);
    this->bondsOfIndex.push_back(bonds);
  }
  this->bondPartnerCoordinatesA =
    Eigen::ArrayXi(3 * this->bondPartnersA.size());
  this->bondPartnerCoordinatesB =
    Eigen::ArrayXi(3 * this->bondPartnersB.size());
  for (Eigen::Index i = 0;
       i < static_cast<Eigen::Index>(this->numBonds + this->numSlipSprings);
       ++i) {
    this->bondsOfIndex[static_cast<size_t>(this->bondPartnersA[i])].push_back(
      static_cast<size_t>(i));
    this->bondsOfIndex[static_cast<size_t>(this->bondPartnersB[i])].push_back(
      static_cast<size_t>(i));
    for (Eigen::Index dir = 0; dir < 3; ++dir) {
      this->bondPartnerCoordinatesA[i * 3 + dir] =
        this->bondPartnersA[i] * 3 + static_cast<int>(dir);
      this->bondPartnerCoordinatesB[i * 3 + dir] =
        this->bondPartnersB[i] * 3 + static_cast<int>(dir);
    }
  }
  for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(this->numAtoms); ++i) {
    // if we already have slip-springs, the functionality must account for
    // that: The idxFunctionalities should not include the slip-springs
    const size_t atomIdx = static_cast<size_t>(i);
    this->idxFunctionalities[i] =
      this->numSlipSprings == 0
        ? static_cast<int>(this->bondsOfIndex[atomIdx].size())
        : std::accumulate(this->bondsOfIndex[atomIdx].begin(),
                          this->bondsOfIndex[atomIdx].end(),
                          0,
                          [&](const int val, const size_t bondIdx) {
                            return val + static_cast<int>(
                                           bondIdx <
                                           static_cast<size_t>(this->numBonds));
                          });
  }
  this->rebuildRelocationTargets();
  this->computeInitialMoleculeIdx();
  this->rebuildPairATable();

  this->resetBondOffsets();
  this->resetBondDuplicationPenalty();

  // simulation state
  this->currentVelocitiesPlus = Eigen::VectorXd::Zero(coordinates.size());
  this->currentVelocities = Eigen::VectorXd::Zero(coordinates.size());
  if (universe.vertexPropertyExists("vx") &&
      universe.vertexPropertyExists("vy") &&
      universe.vertexPropertyExists("vz")) {
    const std::vector<double> vx = universe.getPropertyValues<double>("vx");
    const std::vector<double> vy = universe.getPropertyValues<double>("vy");
    const std::vector<double> vz = universe.getPropertyValues<double>("vz");
    for (size_t i = 0; i < universe.getNrOfAtoms(); ++i) {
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

  const bool useMetal =
    (this->getEffectiveBackend() == DPDBackend::METAL && this->numAtoms > 0);
  if (!useMetal) {
    this->metalStateDirty = true;
    this->markMetalTopologyDirty();
  }

  bool wasInterrupted = false;
  const double halfDt = 0.5 * this->dt;
  const double lambdaDt = this->lambda * this->dt;

  DPDPerformanceTimer timer;
  timer.registerSections(DPDPerformanceSectionNames);

  const pylimer_tools::entities::Box originalBox = this->box;

  {
    ScopedOutputSession outputSession(*this);

    // start iterating over the steps to take; MC and bond formation follow
    // the global step, so that chunked runs keep their configured cadence
    long int step = 0;
    while (step < nSteps) {
      const long int globalStep = this->currentStep;
      if (withMC && ((globalStep % this->nStepsDPD) == 0)) {
        if (useMetal && this->numSlipSprings > 0) {
          // MC only reads coordinates and only changes slip-spring topology,
          // so the GPU keeps the authoritative particle state.
          this->syncCoordinatesFromMetalToCpu();
        }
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
        // addBonds() marks the Metal topology dirty if bonds were formed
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
  // the MC moves sample the canonical ensemble at the thermostat temperature,
  // not at the fluctuating instantaneous kinetic temperature
  const double mcKbT = this->getTargetKbT();
  this->numShifts = 0;
  timer.section(sectionIdx(DPDPerformanceSections::RELOCATION));
  this->numRelocations = this->relocateSlipSprings(mcKbT);
  timer.section(sectionIdx(DPDPerformanceSections::SHIFT));
  for (int i = 0; i < this->nStepsMC; ++i) {
    this->numShifts += this->shiftSlipSprings(mcKbT);
  }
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

  if (wasInterrupted) {
    cleanupInterrupt();
  }

  timer.stop();
  timer.output();
}

long int
DPDSimulator::computeNextMetalBatchLen(const long int step,
                                       const long int nSteps,
                                       const bool withMC) const
{
  const long int adaptiveCap = std::clamp<long int>(
    500000L / std::max<long int>(1L, static_cast<long int>(this->numAtoms)),
    64L,
    256L);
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
  if (!this->doDeformation) {
    this->neighbourlist.resetCoordinates(this->coordinates);
  }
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

  // kinetic term of the stress/pressure
  const double m_over_boxv = 1. / (this->box.getVolume());
  const auto velMat = this->currentVelocities.reshaped(
    3, static_cast<Eigen::Index>(this->numAtoms));
  this->currentStressTensor.noalias() +=
    m_over_boxv * (velMat * velMat.transpose());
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
  this->metalHasAuthoritativeState = true;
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
 * @brief re-calculate stress tensor & pressure
 *
 */
void
DPDSimulator::refreshCurrentState()
{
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
  // kinetic term of the stress/pressure
  const double m_over_boxv = 1. / (this->box.getVolume());
  const auto velMat = this->currentVelocities.reshaped(
    3, static_cast<Eigen::Index>(this->numAtoms));
  this->currentStressTensor.noalias() +=
    m_over_boxv * (velMat * velMat.transpose());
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

/**
 * @brief Sets the bond duplication penalty back to defaults.
 *
 * The bond duplication penalty is here, to enforce
 * "slip springs connecting two already bonded beads do not contribute in
 * the DPD steps"
 */
void
DPDSimulator::resetBondDuplicationPenalty()
{
  this->bondDuplicationPenalty =
    Eigen::ArrayXd::Constant(3 * (this->numBonds + this->numSlipSprings), 1.);
  // this->bondDuplicationPenalty.setConstant(1.);

  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    this->resetBondDuplicationPenalty(i);
  }
}

void
DPDSimulator::resetBondDuplicationPenalty(const size_t atomIdx)
{
  std::unordered_set<size_t> partners;
  partners.reserve(this->bondsOfIndex[atomIdx].size());
  // here as well, we rely on the bonds of index being sorted
  for (const size_t bondIdx : this->bondsOfIndex[atomIdx]) {
    const Eigen::Index bondEigenIdx = static_cast<Eigen::Index>(bondIdx);
    const size_t atomPartnerIdx = static_cast<size_t>(
      this->bondPartnersA[bondEigenIdx] == static_cast<int>(atomIdx)
        ? this->bondPartnersB[bondEigenIdx]
        : this->bondPartnersA[bondEigenIdx]);
    if (bondIdx >= static_cast<size_t>(this->numBonds)) {
      // all others should stay 1 anyway
      this->bondDuplicationPenalty.segment(3 * bondEigenIdx, 3).setConstant(1.);
    }
    if (partners.contains(atomPartnerIdx)) {
      // "real" bonds always contribute -> check that this is a
      // slip-spring
      if (bondIdx >= static_cast<size_t>(this->numBonds)) {
        this->bondDuplicationPenalty.segment(3 * bondEigenIdx, 3).setZero();
      }
    } else {
      partners.insert(atomPartnerIdx);
    }
  }
  this->metalSlipSpringTopologyDirty = true;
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
  this->bondBoxOffsets =
    this->box.getOffset(this->coordinates(this->bondPartnerCoordinatesB) -
                        this->coordinates(this->bondPartnerCoordinatesA));
  this->markMetalTopologyDirty();
}

void
DPDSimulator::resetBondOffset(const int bondIdx)
{
  this->bondBoxOffsets.segment<3>(bondIdx * 3) = this->box.getOffset(
    this->coordinates.segment<3>(3 * this->bondPartnersB[bondIdx]) -
    this->coordinates.segment<3>(3 * this->bondPartnersA[bondIdx]));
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
  const size_t smaller =
    this->bondsOfIndex[atomA].size() <= this->bondsOfIndex[atomB].size()
      ? atomA
      : atomB;
  const size_t other = (smaller == atomA) ? atomB : atomA;
  const int otherInt = static_cast<int>(other);
  const size_t nCovBonds = static_cast<size_t>(this->numBonds);
  for (const size_t bondIdx : this->bondsOfIndex[smaller]) {
    if (bondIdx >= nCovBonds) {
      break;
    }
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
  // a bead next to a crosslink acts as a chain end in the network, if enabled
  return this->allowRelocationInNetwork &&
         std::ranges::any_of(
           this->bondsOfIndex[atomIdx], [&](const size_t bondIdx) {
             if (bondIdx >= static_cast<size_t>(this->numBonds)) {
               return false;
             }
             const Eigen::Index bondEigenIdx =
               static_cast<Eigen::Index>(bondIdx);
             assert(this->bondPartnersA[bondEigenIdx] == atomEigen ||
                    this->bondPartnersB[bondEigenIdx] == atomEigen);
             return this->atomTypes[static_cast<size_t>(
                      this->bondPartnersA[bondEigenIdx])] ==
                      this->crossLinkerType ||
                    this->atomTypes[static_cast<size_t>(
                      this->bondPartnersB[bondEigenIdx])] ==
                      this->crossLinkerType;
           });
}

void
DPDSimulator::rebuildRelocationTargets()
{
  this->isRelocationTarget = Eigen::ArrayXb::Constant(this->numAtoms, false);
  this->chainEndIndices.clear();
  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    if (this->computeIsRelocationTarget(i)) {
      this->isRelocationTarget[static_cast<Eigen::Index>(i)] = true;
      this->chainEndIndices.push_back(i);
    }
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
  const Eigen::Index atomEigen = static_cast<Eigen::Index>(atomIdx);
  const bool shouldBeTarget = this->computeIsRelocationTarget(atomIdx);

  if (shouldBeTarget != this->isRelocationTarget[atomEigen]) {
    this->isRelocationTarget[atomEigen] = shouldBeTarget;
    if (shouldBeTarget) {
      if (!pylimer_tools::utils::contains(this->chainEndIndices, atomIdx)) {
        this->chainEndIndices.push_back(atomIdx);
      }
    } else {
      std::erase(this->chainEndIndices, atomIdx);
    }
  }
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
      neighbors, this->coordinates.segment(3 * atomEigenIdx, 3), cutoff);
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
      Eigen::Vector3d vec = this->coordinates.segment(3 * atomEigenIdx, 3) -
                            this->coordinates.segment(3 * jEigen, 3);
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
    this->addBonds(fromIndices, toIndices, bondTypesToAdd);
#ifndef NDEBUG
    this->validateState();
#endif
  }
}

/**
 * @brief Create a new bond between two nodes
 *
 * CAUTION: this is an expensive operation, involving resizing of Eigen
 * containers etc. Use sparsely.
 *
 * @param fromIdx
 * @param toIdx
 */
void
DPDSimulator::addBond(const long int fromIdx,
                      const long int toIdx,
                      const int bondType)
{
  this->addBonds({ fromIdx }, { toIdx }, { bondType });
}

void
DPDSimulator::addBonds(const std::vector<long int>& fromIndices,
                       const std::vector<long int>& toIndices,
                       const std::vector<int>& bondTypesToAdd)
{
  INVALIDARG_EXP_IFN(
    fromIndices.size() == toIndices.size() &&
      fromIndices.size() == bondTypesToAdd.size(),
    "fromIndices, toIndices, and bondTypesToAdd must have the same size.");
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
  const Eigen::Index oldTotal =
    static_cast<Eigen::Index>(this->numBonds + this->numSlipSprings);
  const Eigen::Index newTotal = oldTotal + static_cast<Eigen::Index>(nNew);

  // allocate space for the new bonds once
  this->bondPartnerCoordinatesA.conservativeResize(3 * newTotal);
  this->bondPartnerCoordinatesB.conservativeResize(3 * newTotal);
  this->bondPartnersA.conservativeResize(newTotal);
  this->bondPartnersB.conservativeResize(newTotal);
  this->bondTypes.conservativeResize(newTotal);
  this->bondBoxOffsets.conservativeResize(3 * newTotal);
  this->bondDuplicationPenalty.conservativeResize(3 * newTotal);
  assert(this->bondPartnersA.size() == this->bondPartnersB.size());
  assert(this->bondPartnersA.size() == this->bondTypes.size());
  assert(this->bondPartnersA.size() == newTotal);

  // move slip-springs to the end to make space for the new covalent bonds
  for (int i = static_cast<int>(newTotal) - 1; i >= this->numBonds + nNew;
       --i) {
    const int src = i - nNew;
    this->bondPartnersA[i] = this->bondPartnersA[src];
    this->bondPartnersB[i] = this->bondPartnersB[src];
    this->bondTypes[i] = this->bondTypes[src];

    for (int dir = 0; dir < 3; ++dir) {
      this->bondPartnerCoordinatesA[i * 3 + dir] =
        this->bondPartnerCoordinatesA[src * 3 + dir];
      this->bondPartnerCoordinatesB[i * 3 + dir] =
        this->bondPartnerCoordinatesB[src * 3 + dir];
      this->bondBoxOffsets[i * 3 + dir] = this->bondBoxOffsets[src * 3 + dir];
      this->bondDuplicationPenalty[i * 3 + dir] =
        this->bondDuplicationPenalty[src * 3 + dir];
    }
  }

  // update all references to shifted slip-springs once
  if (this->numSlipSprings > 0) {
    const size_t oldNumBondsU = static_cast<size_t>(this->numBonds);
    const size_t shiftU = static_cast<size_t>(nNew);
    for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
      for (size_t j = 0; j < this->bondsOfIndex[i].size(); ++j) {
        if (this->bondsOfIndex[i][j] >= oldNumBondsU) {
          this->bondsOfIndex[i][j] += shiftU;
        }
      }
    }
  }

  std::unordered_set<size_t> affectedAtoms;
  affectedAtoms.reserve(2 * fromIndices.size());

  for (int b = 0; b < nNew; ++b) {
    const int newBondIdx = this->numBonds + b;
    const long int fromIdx = fromIndices[static_cast<size_t>(b)];
    const long int toIdx = toIndices[static_cast<size_t>(b)];
    const int bondType = bondTypesToAdd[static_cast<size_t>(b)];

    this->bondTypes[newBondIdx] = bondType;
    this->bondPartnersA[newBondIdx] = static_cast<int>(fromIdx);
    this->bondPartnersB[newBondIdx] = static_cast<int>(toIdx);
    this->bondDuplicationPenalty.segment(3 * newBondIdx, 3).setConstant(1.0);
    for (Eigen::Index dir = 0; dir < 3; ++dir) {
      this->bondPartnerCoordinatesA[3 * newBondIdx + dir] =
        3 * static_cast<int>(fromIdx) + static_cast<int>(dir);
      this->bondPartnerCoordinatesB[3 * newBondIdx + dir] =
        3 * static_cast<int>(toIdx) + static_cast<int>(dir);
    }
    const size_t fromIdxU = static_cast<size_t>(fromIdx);
    const size_t toIdxU = static_cast<size_t>(toIdx);
    pylimer_tools::utils::addToSorted<size_t>(this->bondsOfIndex[fromIdxU],
                                              static_cast<size_t>(newBondIdx));
    pylimer_tools::utils::addToSorted<size_t>(this->bondsOfIndex[toIdxU],
                                              static_cast<size_t>(newBondIdx));

    this->resetBondOffset(newBondIdx);
    this->idxFunctionalities[fromIdx] += 1;
    this->idxFunctionalities[toIdx] += 1;
    affectedAtoms.insert(fromIdxU);
    affectedAtoms.insert(toIdxU);
  }

  this->numBonds += nNew;

  for (const size_t atomIdx : affectedAtoms) {
    this->resetBondDuplicationPenalty(atomIdx);
    this->updateRelocationTargetStatus(atomIdx);
  }

  this->markMetalCovalentTopologyDirty();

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

  // reset neighbour-list in-place to reuse buffer capacities
  this->neighbourlist.initialize(this->coordinates, this->box, 1.0);
  this->metalStateDirty = true;
  this->markMetalTopologyDirty();

  if (refreshState) {
    this->refreshCurrentState();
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

  double pressure = 0.0;
  forces.setZero();
  stressTensor.setZero();

  // actual computation
  // (attractive) bond forces
  timer.section(sectionIdx(DPDPerformanceSections::BOND_FORCE));
  Eigen::VectorXd bondDistances =
    ((coords(this->bondPartnerCoordinatesB) -
      coords(this->bondPartnerCoordinatesA) + this->bondBoxOffsets)
       .array() *
     this->bondDuplicationPenalty)
      .matrix();
  if (this->assumeBoxLargeEnough) {
    this->box.handlePBC(bondDistances);
#ifndef NDEBUG
    const double halfMinBoxL = 0.5 * this->box.getMinPerpendicularThickness();
    const double halfMinBoxLSq = halfMinBoxL * halfMinBoxL;
    for (Eigen::Index i = 0; i < this->bondPartnersA.size(); ++i) {
      const double bondLenSq = bondDistances.segment(3 * i, 3).squaredNorm();
      if (bondLenSq > halfMinBoxLSq) {
        std::cerr
          << "WARNING: Bond " << i << " has length " << std::sqrt(bondLenSq)
          << ", which violates the assumption that the box is large enough"
          << std::endl;
      }
    }
#endif
  } else {
#ifndef NDEBUG
    for (Eigen::Index i = 0; i < this->bondPartnersA.size(); ++i) {
      if (!this->bondBoxOffsets.segment(3 * i, 3).isApprox(
            this->box.getOffset(
              coords(this->bondPartnerCoordinatesB.segment(3 * i, 3)) -
              coords(this->bondPartnerCoordinatesA.segment(3 * i, 3))),
            1e-9)) {
        std::cerr << "INFO: Bond " << i << " spans more than one image."
                  << std::endl;
      }
    }
#endif
  }
  // spring force on partner A per bond: k (1 - r0 / |r|) r. The rest length
  // applies to covalent bonds only (slip-springs keep r0 = 0); it is folded
  // into an effective stretch, so that the force is k * stretch and the virial
  // k * stretch . r. Without a rest length, no extra buffer is needed.
  Eigen::VectorXd bondStretch;
  if (this->bondRestLength > 0.0) {
    bondStretch = bondDistances;
#pragma omp parallel for if (this->numBonds > 10000)
    for (Eigen::Index b = 0; b < static_cast<Eigen::Index>(this->numBonds);
         ++b) {
      const double len = bondDistances.segment<3>(3 * b).norm();
      bondStretch.segment<3>(3 * b) *=
        len > 0.0 ? (1.0 - this->bondRestLength / len) : 0.0;
    }
  }
  const Eigen::VectorXd& stretch =
    this->bondRestLength > 0.0 ? bondStretch : bondDistances;
  forces(this->bondPartnerCoordinatesA) += this->k * stretch;
  forces(this->bondPartnerCoordinatesB) -= this->k * stretch;

  // we use our own parallelization -> temporarily disable Eigen threading
  struct EigenThreadGuard
  {
    int prevThreads;
    EigenThreadGuard()
      : prevThreads(Eigen::nbThreads())
    {
      Eigen::setNbThreads(1);
    }
    ~EigenThreadGuard() { Eigen::setNbThreads(this->prevThreads); }
  };
  const EigenThreadGuard eigenThreadGuard;

  // attractive force -> reduces pressure in the system
  assert(bondDistances.allFinite());
  pressure -= this->k * stretch.dot(bondDistances);
  stressTensor.noalias() -=
    this->k *
    (stretch.reshaped(3, this->bondPartnersA.size()) *
     bondDistances.reshaped(3, this->bondPartnersA.size()).transpose());

  timer.section(sectionIdx(DPDPerformanceSections::PAIR_FORCE));

  if (this->numAtoms > 1) {
    const int maxThreads = this->getNumOmpThreads();
    const size_t maxThreadsU = static_cast<size_t>(maxThreads);
    if (maxThreads > 1) {
      if (this->threadRNGs.size() < maxThreadsU) {
        this->initThreadRNGs();
      }
      if (this->threadLocalForces.size() < maxThreadsU) {
        this->threadLocalForces.resize(maxThreadsU);
      }
      for (size_t t = 0; t < maxThreadsU; ++t) {
        if (this->threadLocalForces[t].size() != forces.size()) {
          this->threadLocalForces[t].resize(forces.size());
        }
      }
    }
    if (this->threadLocalNeighbors.size() < maxThreadsU) {
      this->threadLocalNeighbors.resize(maxThreadsU);
    }
    if (this->threadLocalPairDistances.size() < maxThreadsU) {
      this->threadLocalPairDistances.resize(maxThreadsU);
    }
    if (this->threadLocalPairDistancesSq.size() < maxThreadsU) {
      this->threadLocalPairDistancesSq.resize(maxThreadsU);
    }
    const int initialNeighborCap =
      computeNeighborBufferCap(this->numAtoms, cutoff, this->box.getVolume());
    for (size_t t = 0; t < maxThreadsU; ++t) {
      if (this->threadLocalNeighbors[t].size() < initialNeighborCap) {
        this->threadLocalNeighbors[t].resize(initialNeighborCap);
      }
      if (this->threadLocalPairDistances[t].cols() < initialNeighborCap) {
        this->threadLocalPairDistances[t].resize(3, initialNeighborCap);
      }
      if (this->threadLocalPairDistancesSq[t].size() < initialNeighborCap) {
        this->threadLocalPairDistancesSq[t].resize(initialNeighborCap);
      }
    }

    const double invCutoff = 1.0 / cutoff;
    const bool usePairATable = this->pairATable.size() > 0;
    const bool conservativeVirialOnly =
      this->pairVirialContribution == PairVirialContribution::CONSERVATIVE_ONLY;

    // actually loop the atoms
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
      std::uniform_real_distribution<double> localDist =
        this->uniform_rand_mean0std1;

      Eigen::VectorXd& localForces =
        (numThreads == 1) ? forces
                          : this->threadLocalForces[static_cast<size_t>(tid)];
      if (numThreads > 1) {
        localForces.setZero();
      }
      Eigen::Matrix3d localStress = Eigen::Matrix3d::Zero();
      double localPressure = 0.0;
      Eigen::ArrayXi& neighbors =
        this->threadLocalNeighbors[static_cast<size_t>(tid)];
      Eigen::Matrix3Xd& pairDistances =
        this->threadLocalPairDistances[static_cast<size_t>(tid)];
      Eigen::ArrayXd& pairDistancesSq =
        this->threadLocalPairDistancesSq[static_cast<size_t>(tid)];

      const double sigmaOverSqrtDt = this->sigma / std::sqrt(timeStep);
      Eigen::Vector3d pairdistanceNormed;
      Eigen::Vector3d velocitydiff;
      Eigen::Vector3d pairForce;

      // need to fix the schedule as with higher i, the workload gets much
      // less
#pragma omp for schedule(dynamic, 16)
      for (Eigen::Index i = 0;
           i < static_cast<Eigen::Index>(this->numAtoms - 1);
           ++i) {
        // the table is symmetric: column i is row i
        const double* const aRowI =
          usePairATable
            ? this->pairATable
                .col(this->compactAtomTypeIdx[static_cast<size_t>(i)])
                .data()
            : nullptr;
        const int numNeighbors =
          this->neighbourlist.getHigherIndicesWithinCutoff(neighbors,
                                                           pairDistances,
                                                           pairDistancesSq,
                                                           coords,
                                                           static_cast<int>(i),
                                                           cutoff);

        // pair forces
        for (Eigen::Index neigh_idx = 0; neigh_idx < numNeighbors;
             ++neigh_idx) {
          const Eigen::Index j =
            static_cast<Eigen::Index>(neighbors[neigh_idx]);
          const Eigen::Vector3d pairdistance = pairDistances.col(neigh_idx);
          const double rNorm2 = pairDistancesSq[neigh_idx];
          if (rNorm2 == 0.) {
            std::cerr << "WARNING: zero distance between atoms " << i << " and "
                      << j << "." << std::endl;
            continue;
          }

          const double rNorm = std::sqrt(rNorm2);
          if (rNorm >= cutoff) {
            continue;
          }
          const double weightR = 1.0 - rNorm * invCutoff;
          const double weightD = weightR * weightR;
          pairdistanceNormed = pairdistance / rNorm;

          // dissipative/drag force
          velocitydiff =
            velocities.segment<3>(3 * i) - velocities.segment<3>(3 * j);
          const double rij_dot_vij = pairdistanceNormed.dot(velocitydiff);
          const double gamma_weighted_rij_dot_vij =
            this->gamma * weightD * rij_dot_vij;

          // conservative repulsion force - dissipative/drag force
          const double aij =
            usePairATable
              ? aRowI[this->compactAtomTypeIdx[static_cast<size_t>(j)]]
              : this->A;
          const double conservativeForce = aij * weightR;
          double pairForceConst =
            conservativeForce - gamma_weighted_rij_dot_vij;

          // random force
          const double constant_rnd_prefix = weightR * sigmaOverSqrtDt;
          const double random_val = localDist(localRng);

          pairForceConst += constant_rnd_prefix * random_val;

          // back to 3D/Eigen Vector
          pairForce = pairForceConst * pairdistanceNormed;

          // actually assign the new forces
          localForces.segment<3>(3 * i) += pairForce;
          localForces.segment<3>(3 * j) -= pairForce;

          // pressure update: repulsive force -> increases pressure
          const Eigen::Vector3d virialForce =
            conservativeVirialOnly
              ? Eigen::Vector3d(conservativeForce * pairdistanceNormed)
              : pairForce;
          localPressure += virialForce.dot(pairdistance);
          assert(std::isfinite(localPressure));
          localStress.noalias() += virialForce * pairdistance.transpose();
        }
      }

#pragma omp critical
      {
        stressTensor.noalias() += localStress;
        pressure += localPressure;
      }

      if (numThreads > 1) {
#pragma omp for schedule(static)
        for (Eigen::Index c = 0; c < forces.size(); ++c) {
          double sum = 0.0;
          for (int t = 0; t < numThreads; ++t) {
            sum += this->threadLocalForces[static_cast<size_t>(t)][c];
          }
          forces[c] += sum;
        }
      }
    }
  }

  pressure /= (3. * this->box.getVolume());
  stressTensor /= this->box.getVolume();
#ifndef NDEBUG
  assert(APPROX_REL_EQUAL(stressTensor.trace() / 3., pressure, 1e-5));
#endif
  return pressure;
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
  // Translate atom IDS to indices of the local structure
  Eigen::ArrayXi coordinateIndices =
    Eigen::ArrayXi(static_cast<Eigen::Index>(3 * atomIdsToMeasure.size()));
#pragma omp parallel for if (atomIdsToMeasure.size() > 500)
  for (Eigen::Index i = 0;
       i < static_cast<Eigen::Index>(atomIdsToMeasure.size());
       ++i) {
    const size_t atomId = atomIdsToMeasure[static_cast<size_t>(i)];
    const int index = static_cast<int>(
      this->universe.getIdxByAtomId(static_cast<long int>(atomId)));
    coordinateIndices[3 * i] = 3 * index;
    coordinateIndices[3 * i + 1] = 3 * index + 1;
    coordinateIndices[3 * i + 2] = 3 * index + 2;
  }

  // Remember to measure these relative to the current time-step
  msdMeasuredIndices.push_back(coordinateIndices);
  msdOrigins.push_back(this->coordinates(coordinateIndices));
  msdOriginTimesteps.push_back(static_cast<size_t>(this->currentStep));
}

bool
DPDSimulator::acceptMetropolisMove(const double deltaEnergy, const double kbT)
{
  if (deltaEnergy <= 0.0) {
    return true;
  }
  if (kbT <= 0.0) {
    return false;
  }
  const double factor = std::exp(-deltaEnergy / kbT);
  return this->uniform_rand_between_0_1(this->e2) < factor;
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
    this->coordinates.segment(3 * centerEigen, 3),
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
    Eigen::Vector3d distance = this->coordinates.segment(3 * centerEigen, 3) -
                               this->coordinates.segment(3 * neighEigen, 3);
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

std::vector<size_t>
DPDSimulator::collectAnchorCandidates() const
{
  std::vector<size_t> result;
  result.reserve(static_cast<size_t>(this->numAtoms));
  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    if (this->isSlipSpringAnchorCandidate(i)) {
      result.push_back(i);
    }
  }
  return result;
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
  std::vector<size_t> sourceIds = this->collectAnchorCandidates();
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
    static_cast<Eigen::Index>(this->numBonds + this->numSlipSprings);
  const Eigen::Index numNew = static_cast<Eigen::Index>(partnerA.size());
  this->bondPartnersA.conservativeResize(sizeBefore + numNew);
  this->bondPartnersB.conservativeResize(sizeBefore + numNew);
  this->bondPartnerCoordinatesA.conservativeResize(3 * (sizeBefore + numNew));
  this->bondPartnerCoordinatesB.conservativeResize(3 * (sizeBefore + numNew));
  this->bondTypes.conservativeResize(sizeBefore + numNew);
  this->bondBoxOffsets.conservativeResize(3 * (sizeBefore + numNew));
  this->bondDuplicationPenalty.conservativeResize(3 * (sizeBefore + numNew));

  this->bondPartnersA.segment(sizeBefore, numNew) =
    Eigen::Map<const Eigen::ArrayXst, Eigen::Unaligned>(partnerA.data(), numNew)
      .cast<int>();
  this->bondPartnersB.segment(sizeBefore, numNew) =
    Eigen::Map<const Eigen::ArrayXst, Eigen::Unaligned>(partnerB.data(), numNew)
      .cast<int>();
  this->bondTypes.segment(sizeBefore, numNew) = bondType;

  for (Eigen::Index i = sizeBefore; i < sizeBefore + numNew; ++i) {
    this->bondsOfIndex[static_cast<size_t>(this->bondPartnersA[i])].push_back(
      static_cast<size_t>(i));
    this->bondsOfIndex[static_cast<size_t>(this->bondPartnersB[i])].push_back(
      static_cast<size_t>(i));
    for (Eigen::Index dir = 0; dir < 3; ++dir) {
      this->bondPartnerCoordinatesA[i * 3 + dir] =
        this->bondPartnersA[i] * 3 + static_cast<int>(dir);
      this->bondPartnerCoordinatesB[i * 3 + dir] =
        this->bondPartnersB[i] * 3 + static_cast<int>(dir);
    }
    this->resetBondOffset(static_cast<int>(i));
    this->resetBondDuplicationPenalty(
      static_cast<size_t>(this->bondPartnersA[i]));
    this->resetBondDuplicationPenalty(
      static_cast<size_t>(this->bondPartnersB[i]));
  }

  this->numSlipSprings += static_cast<int>(partnerA.size());
  this->metalSlipSpringTopologyDirty = true;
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
  if (this->chainEndIndices.empty() || this->numSlipSprings == 0) {
    return 0;
  }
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
    if ((!(this->isRelocationTarget[static_cast<Eigen::Index>(partnerA)] ||
           this->isRelocationTarget[static_cast<Eigen::Index>(partnerB)])) &&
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
      this->coordinates.segment(
        static_cast<Eigen::Index>(candidatePartnerIndex * 3), 3) -
      this->coordinates.segment(candidateEigenIdx * 3, 3);
    this->box.handlePBC(bondDistanceNew);
    const double bondEnergyNew = 0.5 * this->k * bondDistanceNew.squaredNorm();
    if (this->acceptMetropolisMove(bondEnergyNew - bondEnergyNow, kbT)) {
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
  if (this->numSlipSprings == 0 || this->numAtoms == 0) {
    return 0;
  }
  int n_accept = 0;
  std::vector<size_t> candidates;
  std::vector<size_t> anchorCandidates;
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
      this->bondBoxOffsets.segment(3 * springEigenIdx, 3);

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
      if (anchorCandidates.empty()) {
        anchorCandidates = this->collectAnchorCandidates();
      }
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
      if (!anchorCandidates.empty()) {
        std::uniform_int_distribution<size_t> idxDist(
          0, anchorCandidates.size() - 1);
        constexpr size_t maxRandomProbes = 16;
        for (size_t probe = 0; probe < maxRandomProbes && !relocated; ++probe) {
          relocated = tryRelocateAt(anchorCandidates[idxDist(this->e2)]);
        }
        const size_t startIdx = idxDist(this->e2);
        for (size_t offset = 0; offset < anchorCandidates.size() && !relocated;
             ++offset) {
          relocated = tryRelocateAt(
            anchorCandidates[(startIdx + offset) % anchorCandidates.size()]);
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

bool
DPDSimulator::proposeRailStep(const size_t partner,
                              size_t& newPartner,
                              Eigen::Vector3d& deltaR,
                              Eigen::Vector3d& deltaOffset)
{
  const Eigen::Index partnerEigen = static_cast<Eigen::Index>(partner);
  int distrLimit = this->idxFunctionalities[partnerEigen] - 1;
  if (distrLimit < 0) {
    // an end on a free bead (only possible for slip-springs passed in with the
    // universe) has no chain to move along
    return false;
  }
  if (distrLimit == 0 && this->shiftPossibilityEmpty) {
    distrLimit += 1;
  }
  std::uniform_int_distribution<int> dist(0, distrLimit);
  const int randomIdx = dist(this->e2);
  if (randomIdx >= this->idxFunctionalities[partnerEigen]) {
    RUNTIME_EXP_IFN(this->shiftPossibilityEmpty, "Invalid state.");
    return false;
  }
  const size_t selectedRailBond =
    this->bondsOfIndex[partner][static_cast<size_t>(randomIdx)];
  const Eigen::Index railBondEigen =
    static_cast<Eigen::Index>(selectedRailBond);
  assert(this->bondPartnersA[railBondEigen] == static_cast<int>(partner) ||
         this->bondPartnersB[railBondEigen] == static_cast<int>(partner));
  const bool shiftEndIsFirstOnRailBond =
    this->bondPartnersA[railBondEigen] == static_cast<int>(partner);
  newPartner = static_cast<size_t>(shiftEndIsFirstOnRailBond
                                     ? this->bondPartnersB[railBondEigen]
                                     : this->bondPartnersA[railBondEigen]);
  deltaOffset = (shiftEndIsFirstOnRailBond ? 1.0 : -1.0) *
                this->bondBoxOffsets.segment(3 * railBondEigen, 3);
  deltaR =
    (this->coordinates.segment(static_cast<Eigen::Index>(newPartner) * 3, 3) -
     this->coordinates.segment(partnerEigen * 3, 3)) +
    deltaOffset;
  return true;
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

  size_t newPartnerA = partnerA;
  Eigen::Vector3d deltaRA = Eigen::Vector3d::Zero();
  Eigen::Vector3d deltaOffsetA = Eigen::Vector3d::Zero();
  if (!this->proposeRailStep(partnerA, newPartnerA, deltaRA, deltaOffsetA)) {
    return false;
  }

  size_t newPartnerB = partnerB;
  Eigen::Vector3d deltaRB = Eigen::Vector3d::Zero();
  Eigen::Vector3d deltaOffsetB = Eigen::Vector3d::Zero();
  if (!this->proposeRailStep(partnerB, newPartnerB, deltaRB, deltaOffsetB)) {
    return false;
  }

  if (!this->isSlipSpringAnchorCandidate(newPartnerA) ||
      !this->isSlipSpringAnchorCandidate(newPartnerB) ||
      (newPartnerA == newPartnerB && this->slipSpringCollapseHandling ==
                                       SlipSpringCollapseHandling::REJECT)) {
    return false;
  }

  const Eigen::Vector3d bondDistanceNow =
    this->computeBondDistance(static_cast<int>(springIdx));
  const double bondEnergyNow = 0.5 * this->k * bondDistanceNow.squaredNorm();
  Eigen::Vector3d bondDistanceNew = bondDistanceNow - deltaRA + deltaRB;
  if (this->assumeBoxLargeEnough) {
    this->box.handlePBC(bondDistanceNew);
  }
  const double bondEnergyNew = 0.5 * this->k * bondDistanceNew.squaredNorm();
  const bool accept =
    this->acceptMetropolisMove(bondEnergyNew - bondEnergyNow, kbT);
  if (accept) {
    const Eigen::Vector3d newOffset =
      this->bondBoxOffsets.segment(3 * springEigenIdx, 3) - deltaOffsetA +
      deltaOffsetB;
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
  const size_t oldPartnerA =
    static_cast<size_t>(this->bondPartnersA[springEigenIdx]);
  const size_t oldPartnerB =
    static_cast<size_t>(this->bondPartnersB[springEigenIdx]);

  size_t replacementPartner = endToShift;
  Eigen::Vector3d deltaR = Eigen::Vector3d::Zero();
  Eigen::Vector3d deltaOffset = Eigen::Vector3d::Zero();
  if (!this->proposeRailStep(
        endToShift, replacementPartner, deltaR, deltaOffset)) {
    return false;
  }
  const size_t otherPartner = shiftEndIsFirst ? oldPartnerB : oldPartnerA;
  if (!this->isSlipSpringAnchorCandidate(replacementPartner) ||
      (replacementPartner == otherPartner &&
       this->slipSpringCollapseHandling ==
         SlipSpringCollapseHandling::REJECT)) {
    return false;
  }

  const Eigen::Vector3d bondDistanceNow =
    this->computeBondDistance(static_cast<int>(springIdx));
  const double bondEnergyNow = 0.5 * this->k * bondDistanceNow.squaredNorm();
  Eigen::Vector3d bondDistanceNew =
    bondDistanceNow + (shiftEndIsFirst ? -1.0 : 1.0) * deltaR;
  if (this->assumeBoxLargeEnough) {
    this->box.handlePBC(bondDistanceNew);
  }
  const double bondEnergyNew = 0.5 * this->k * bondDistanceNew.squaredNorm();
  const bool accept =
    this->acceptMetropolisMove(bondEnergyNew - bondEnergyNow, kbT);
  if (accept) {
    const size_t newPartnerA =
      shiftEndIsFirst ? replacementPartner : oldPartnerA;
    const size_t newPartnerB =
      shiftEndIsFirst ? oldPartnerB : replacementPartner;
    const Eigen::Vector3d newOffset =
      this->bondBoxOffsets.segment(3 * springEigenIdx, 3) +
      (shiftEndIsFirst ? -1.0 : 1.0) * deltaOffset;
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
  INVALIDARG_EXP_IFN(
    (this->atomTypes[newPartnerA] != this->crossLinkerType ||
     this->idxFunctionalities[static_cast<Eigen::Index>(newPartnerA)] <= 2) &&
      (this->atomTypes[newPartnerB] != this->crossLinkerType ||
       this->idxFunctionalities[static_cast<Eigen::Index>(newPartnerB)] <= 2),
    "Cannot form slip-springs with crosslinkers.");

  const size_t oldPartnerA =
    static_cast<size_t>(this->bondPartnersA[springEigenIdx]);
  const size_t oldPartnerB =
    static_cast<size_t>(this->bondPartnersB[springEigenIdx]);

  if (oldPartnerA == newPartnerA && oldPartnerB == newPartnerB) {
    if (explicitOffset != nullptr) {
      this->bondBoxOffsets.segment(3 * springEigenIdx, 3) = *explicitOffset;
    } else {
      this->resetBondOffset(static_cast<int>(springIdx));
    }
    this->metalSlipSpringTopologyDirty = true;
    return;
  }

  auto eraseOneFromPartner = [&](const size_t partnerIdx) {
    const Eigen::Index partnerEigen = static_cast<Eigen::Index>(partnerIdx);
    std::vector<size_t>& partnerBonds = this->bondsOfIndex[partnerIdx];
    for (size_t i = static_cast<size_t>(this->idxFunctionalities[partnerEigen]);
         i < partnerBonds.size();
         ++i) {
      if (partnerBonds[i] == springIdx) {
        partnerBonds.erase(partnerBonds.begin() +
                           static_cast<std::ptrdiff_t>(i));
        return;
      }
    }
    this->validateState();
    throw std::runtime_error("Invalid internal state: replacing slip-spring "
                             "partner, but did not find it internally.");
  };

  eraseOneFromPartner(oldPartnerA);
  eraseOneFromPartner(oldPartnerB);

  this->bondPartnersA[springEigenIdx] = static_cast<int>(newPartnerA);
  this->bondPartnersB[springEigenIdx] = static_cast<int>(newPartnerB);
  for (Eigen::Index dir = 0; dir < 3; ++dir) {
    this->bondPartnerCoordinatesA[3 * springEigenIdx + dir] =
      3 * static_cast<int>(newPartnerA) + static_cast<int>(dir);
    this->bondPartnerCoordinatesB[3 * springEigenIdx + dir] =
      3 * static_cast<int>(newPartnerB) + static_cast<int>(dir);
  }

  if (explicitOffset != nullptr) {
    this->bondBoxOffsets.segment(3 * springEigenIdx, 3) = *explicitOffset;
  } else {
    this->resetBondOffset(static_cast<int>(springIdx));
  }

  pylimer_tools::utils::addToSorted<size_t>(this->bondsOfIndex[newPartnerA],
                                            springIdx);
  pylimer_tools::utils::addToSorted<size_t>(this->bondsOfIndex[newPartnerB],
                                            springIdx);

  this->resetBondDuplicationPenalty(oldPartnerA);
  if (oldPartnerB != oldPartnerA) {
    this->resetBondDuplicationPenalty(oldPartnerB);
  }
  if (newPartnerA != oldPartnerA && newPartnerA != oldPartnerB) {
    this->resetBondDuplicationPenalty(newPartnerA);
  }
  if (newPartnerB != oldPartnerA && newPartnerB != oldPartnerB &&
      newPartnerB != newPartnerA) {
    this->resetBondDuplicationPenalty(newPartnerB);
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

  for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(this->numAtoms * 3);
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
      neighbors, this->coordinates.segment(3 * iEigen, 3), cutoff);
    const Eigen::ArrayXi neighbors2 =
      this->neighbourlist.getIndicesCloseToCoordinates(
        this->coordinates.segment(3 * iEigen, 3), cutoff);
    RUNTIME_EXP_IFN(
      (neighbors.segment(0, numNeighbors) == neighbors2).all(),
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
      Eigen::Vector3d pairDistance = this->coordinates.segment(3 * iEigen, 3) -
                                     this->coordinates.segment(3 * jEigen, 3);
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
      Eigen::Vector3d pairDistance = this->coordinates.segment(3 * iEigen, 3) -
                                     this->coordinates.segment(3 * jEigen, 3);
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
          this->coordinates.segment(3 * iEigen, 3),
          this->coordinates.segment(3 * static_cast<Eigen::Index>(diff_j), 3),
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
  Eigen::VectorXd bondDistances =
    this->coordinates(this->bondPartnerCoordinatesB) -
    this->coordinates(this->bondPartnerCoordinatesA) + this->bondBoxOffsets;
  if (this->assumeBoxLargeEnough) {
    // this should not do anything anymore, here,
    // assuming the assumption holds.
    this->box.handlePBC(bondDistances);
  }

  return bondDistances
    .reshaped(3,
              static_cast<Eigen::Index>(this->numBonds + this->numSlipSprings))
    .colwise()
    .norm()
    .transpose();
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
  RUNTIME_EXP_IFN(this->bondsOfIndex.size() ==
                    static_cast<size_t>(this->numAtoms),
                  "State violation: bonds of indices distributed incorrectly.");
  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    const Eigen::Index iEigen = static_cast<Eigen::Index>(i);
    const int num_actual_bonds = std::accumulate(
      this->bondsOfIndex[i].begin(),
      this->bondsOfIndex[i].end(),
      0,
      [&](const int val, const size_t bondIdx) {
        return val +
               static_cast<int>(bondIdx < static_cast<size_t>(this->numBonds));
      });
    if (this->numSlipSprings == 0) {
      RUNTIME_EXP_IFN(num_actual_bonds ==
                        static_cast<int>(this->bondsOfIndex[i].size()),
                      "State violation: bonds of index " + std::to_string(i) +
                        " were not counted appropriately.");
    }
    RUNTIME_EXP_IFN(this->idxFunctionalities[iEigen] == num_actual_bonds,
                    "State violation: inconsistent idx functionalities");
    RUNTIME_EXP_IFN(this->isRelocationTarget[iEigen] ==
                      this->computeIsRelocationTarget(i),
                    "Relocation target status of bead " + std::to_string(i) +
                      " is out of date.");
    for (size_t j = 0; j < this->bondsOfIndex[i].size(); ++j) {
      if (j < static_cast<size_t>(this->idxFunctionalities[iEigen])) {
        RUNTIME_EXP_IFN(this->bondsOfIndex[i][j] <
                          static_cast<size_t>(this->numBonds),
                        "Expect bonds to come before slip springs.");
      } else {
        RUNTIME_EXP_IFN(this->bondsOfIndex[i][j] >=
                          static_cast<size_t>(this->numBonds),
                        "Expect bonds to come before slip springs.");
      }
      if (j > 0) {
        RUNTIME_EXP_IFN(this->bondsOfIndex[i][j] > this->bondsOfIndex[i][j - 1],
                        "Require bonds of atom to be sorted.");
      }
    }
  }
  RUNTIME_EXP_IFN(this->isRelocationTarget.size() == this->numAtoms,
                  "State violation: size of relocation targets incorrect.");
  RUNTIME_EXP_IFN(this->isRelocationTarget.cast<int>().sum() ==
                    static_cast<Eigen::Index>(this->chainEndIndices.size()),
                  "Expect relocation targets to be equal to chain ends.");
  for (const size_t i : this->chainEndIndices) {
    const Eigen::Index iEigen = static_cast<Eigen::Index>(i);
    RUNTIME_EXP_IFN(this->isRelocationTarget[iEigen],
                    "Expect chain ends to be relocation targets.");
    RUNTIME_EXP_IFN(this->idxFunctionalities[iEigen] <= 1 ||
                      this->allowRelocationInNetwork,
                    "Expect chain ends to have a functionality of 1, have "
                    "relocation in network enabled");
  }
  // bonds
  RUNTIME_EXP_IFN(this->bondPartnersA.size() == this->bondPartnersB.size(),
                  "State violation: nr of bonds inconsistent.");
  RUNTIME_EXP_IFN(this->bondPartnerCoordinatesA.size() ==
                    3 * this->bondPartnersA.size(),
                  "State violation: nr of bonds inconsistent.");
  RUNTIME_EXP_IFN(this->bondPartnerCoordinatesB.size() ==
                    3 * this->bondPartnersB.size(),
                  "State violation: nr of bonds inconsistent.");
  RUNTIME_EXP_IFN(this->bondTypes.size() == this->bondPartnersA.size(),
                  "State violation: nr of bonds inconsistent.");
  RUNTIME_EXP_IFN(this->bondPartnersB.size() ==
                    this->numBonds + this->numSlipSprings,
                  "State violation: nr of bonds inconsistent.");
  RUNTIME_EXP_IFN(this->bondBoxOffsets.size() ==
                    (this->numBonds + this->numSlipSprings) * 3,
                  "State violation: nr of box bond offsets incorrect.");
  RUNTIME_EXP_IFN(
    this->bondDuplicationPenalty.size() ==
      (this->numBonds + this->numSlipSprings) * 3,
    "State violation: nr of bond duplication penalities incorrect: got " +
      std::to_string(this->bondDuplicationPenalty.size()) + " for " +
      std::to_string(this->numBonds + this->numSlipSprings) + "bonds.");

  // bond duplication penalty
  std::unordered_set<size_t> partners;
  for (size_t i = 0; i < static_cast<size_t>(this->numAtoms); ++i) {
    partners.clear();
    // here as well, we rely on the bonds of index being sorted
    for (const size_t bondIdx : this->bondsOfIndex[i]) {
      const Eigen::Index bondEigenIdx = static_cast<Eigen::Index>(bondIdx);
      const size_t atomPartnerIdx = static_cast<size_t>(
        this->bondPartnersA[bondEigenIdx] == static_cast<int>(i)
          ? this->bondPartnersB[bondEigenIdx]
          : this->bondPartnersA[bondEigenIdx]);
      bool expectZero = false;
      if (partners.contains(atomPartnerIdx)) {
        // "real" bonds always contribute -> check that this is a
        // slip-spring
        if (bondIdx >= static_cast<size_t>(this->numBonds)) {
          expectZero = true;
        }
      } else {
        partners.insert(atomPartnerIdx);
      }
      RUNTIME_EXP_IFN(
        this->bondDuplicationPenalty.segment(3 * bondEigenIdx, 3)
          .isApprox(Eigen::Array3d::Constant(expectZero ? 0. : 1.)),
        "Incorrect bondDuplicationPenalty: found bond " +
          std::to_string(bondIdx) + " of " + std::to_string(this->numBonds) +
          " (+ " + std::to_string(this->numSlipSprings) + ") to should have " +
          std::to_string(expectZero ? 0 : 1) + " but it did not (" +
          std::to_string(
            this->bondDuplicationPenalty.segment(3 * bondEigenIdx, 3).sum()) +
          ").");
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
  RUNTIME_EXP_IFN(
    !(this->bondPartnersA.array() == this->bondPartnersB.array()).any(),
    "Bonds with oneself are not allowed.");
  // loop springs
  for (Eigen::Index i = 0; i < this->numBonds + this->numSlipSprings; ++i) {
    for (Eigen::Index dir = 0; dir < 3; ++dir) {
      RUNTIME_EXP_IFN(
        this->bondPartnerCoordinatesA[i * 3 + dir] ==
          this->bondPartnersA[i] * 3 + static_cast<int>(dir),
        "Bond partners not accurate: got partner coordinate idx " +
          std::to_string(this->bondPartnerCoordinatesA[i * 3 + dir]) +
          " but expected " +
          std::to_string(this->bondPartnersA[i] * 3 + static_cast<int>(dir)) +
          " at index " + std::to_string(i) + " and dir " + std::to_string(dir) +
          ".");
      RUNTIME_EXP_IFN(
        this->bondPartnerCoordinatesB[i * 3 + dir] ==
          this->bondPartnersB[i] * 3 + static_cast<int>(dir),
        "Bond partners not accurate: got partner coordinate idx " +
          std::to_string(this->bondPartnerCoordinatesB[i * 3 + dir]) +
          " but expected " +
          std::to_string(this->bondPartnersB[i] * 3 + static_cast<int>(dir)) +
          " at index " + std::to_string(i) + " and dir " + std::to_string(dir) +
          ".");
    }
    RUNTIME_EXP_IFN(
      pylimer_tools::utils::contains(
        this->bondsOfIndex[static_cast<size_t>(this->bondPartnersA[i])],
        static_cast<size_t>(i)),
      "Reverse-link is incorrect. Bond " + std::to_string(i) + " (of " +
        std::to_string(this->numBonds) +
        ") was not found in bonds of partner A, " +
        std::to_string(this->bondPartnersA[i]) + ".");
    RUNTIME_EXP_IFN(
      pylimer_tools::utils::contains(
        this->bondsOfIndex[static_cast<size_t>(this->bondPartnersB[i])],
        static_cast<size_t>(i)),
      "Reverse-link is incorrect. Bond " + std::to_string(i) + " (of " +
        std::to_string(this->numBonds) +
        ") was not found in bonds of partner B, " +
        std::to_string(this->bondPartnersB[i]) + ".");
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
