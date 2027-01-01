#include "MEHPSimulator.h"
#include "./MEHPLinearSystemSolver.h"
#include "./MEHPNetworkInternal.h"
#include "./MEHPNonlinearOptimizationSolver.h"
#include "./MEHPSlipLinkRelaxationSolver.h"
#include <Eigen/Dense>
#include <cmath>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <utility>

namespace pylimer_tools::sim::mehp {

void
MEHPSimulator::enforce2DInvariant()
{
  if (!this->is2D || this->network.nrOfLinks == 0) {
    return;
  }
  const Eigen::Index nLinks =
    static_cast<Eigen::Index>(this->network.nrOfLinks);
  const Eigen::Index expectedSize = 3 * nLinks;
  if (this->network.coordinates.size() == expectedSize) {
    this->network.coordinates.reshaped(3, nLinks).row(2).setZero();
  }
  if (this->currentDisplacements.size() == expectedSize) {
    this->currentDisplacements.reshaped(3, nLinks).row(2).setZero();
  }
}

void
MEHPSimulator::validateDeserializedState() const
{
  RUNTIME_EXP_IFN(this->forceEvaluator != nullptr,
                  "Deserialized MEHPSimulator has a null force evaluator.");
  RUNTIME_EXP_IFN(
    this->currentDisplacements.size() ==
      static_cast<Eigen::Index>(3 * this->network.nrOfLinks),
    "Deserialized MEHPSimulator displacement vector size mismatch.");
  this->network.validate(this->currentDisplacements);
}

void
MEHPSimulator::initializeAfterNetworkConstruction()
{
  if (this->forceEvaluator == nullptr) {
    this->forceEvaluator = std::make_shared<HookeanForceEvaluator>(1.0);
  }
  this->currentDisplacements = Eigen::VectorXd::Zero(
    static_cast<Eigen::Index>(3 * this->network.nrOfLinks));
  this->enforce2DInvariant();
  this->network.validate(this->currentDisplacements);
}

MEHPSimulator::MEHPSimulator(const MEHPNetwork& net,
                             std::shared_ptr<MEHPForceEvaluator> evaluator,
                             const bool is2DIn,
                             const int crossLinkerTypeIn)
  : OutputSupportingSimulation()
  , network(net)
  , currentDisplacements()
  , forceEvaluator(std::move(evaluator))
  , is2D(is2DIn)
  , crossLinkerType(crossLinkerTypeIn)
  , lastSolveResult()
  , simulationHasRun(false)
{
  this->initializeAfterNetworkConstruction();
}

MEHPSimulator::MEHPSimulator(MEHPNetwork&& net,
                             std::shared_ptr<MEHPForceEvaluator> evaluator,
                             const bool is2DIn,
                             const int crossLinkerTypeIn)
  : OutputSupportingSimulation()
  , network(std::move(net))
  , currentDisplacements()
  , forceEvaluator(std::move(evaluator))
  , is2D(is2DIn)
  , crossLinkerType(crossLinkerTypeIn)
  , lastSolveResult()
  , simulationHasRun(false)
{
  this->initializeAfterNetworkConstruction();
}

MEHPSimulator::MEHPSimulator(
  const pylimer_tools::entities::Universe& universe,
  const pylimer_tools::topo::entanglement_detection::AtomPairEntanglements&
    entanglements,
  const int crossLinkerTypeIn,
  const EntanglementMode entanglementMode,
  std::shared_ptr<MEHPForceEvaluator> evaluator,
  const bool is2DIn,
  const bool keep2FunctionalCrosslinkers,
  const bool removePrimaryLoops,
  const bool assumeBoxLargeEnough)
  : OutputSupportingSimulation()
  , network(MEHPNetwork::fromUniverse(universe,
                                      entanglements,
                                      crossLinkerTypeIn,
                                      entanglementMode,
                                      keep2FunctionalCrosslinkers,
                                      removePrimaryLoops,
                                      assumeBoxLargeEnough))
  , currentDisplacements()
  , forceEvaluator(std::move(evaluator))
  , is2D(is2DIn)
  , crossLinkerType(crossLinkerTypeIn)
  , lastSolveResult()
  , simulationHasRun(false)
{
  this->initializeAfterNetworkConstruction();
}

MEHPSimulator::MEHPSimulator(
  const pylimer_tools::entities::Box& box,
  const CrosslinkerUniverse& cu,
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
    entanglements,
  const int crossLinkerTypeIn,
  const EntanglementMode entanglementMode,
  std::shared_ptr<MEHPForceEvaluator> evaluator,
  const bool is2DIn,
  const bool removeDanglingChains,
  const bool includeFreeChains,
  const bool removePrimaryLoops,
  const bool assumeBoxLargeEnough)
  : OutputSupportingSimulation()
  , network(MEHPNetwork::fromCrosslinkerUniverse(box,
                                                 cu,
                                                 entanglements,
                                                 entanglementMode,
                                                 removeDanglingChains,
                                                 includeFreeChains,
                                                 removePrimaryLoops,
                                                 assumeBoxLargeEnough))
  , currentDisplacements()
  , forceEvaluator(std::move(evaluator))
  , is2D(is2DIn)
  , crossLinkerType(crossLinkerTypeIn)
  , lastSolveResult()
  , simulationHasRun(false)
{
  this->initializeAfterNetworkConstruction();
}

MEHPSimulator
MEHPSimulator::constructWithRandomEntanglements(
  const pylimer_tools::entities::Universe& universe,
  const size_t nrOfEntanglementsToSample,
  const double upperSamplingCutoff,
  const double lowerSamplingCutoff,
  const size_t minNrOfEntanglements,
  const double sameStrandCutoff,
  const std::string& seed,
  const int crossLinkerType,
  const EntanglementMode entanglementMode,
  const bool ignoreCrosslinks,
  const pylimer_tools::topo::entanglement_detection::EntanglementFilteringMode
    filteringMode,
  std::shared_ptr<MEHPForceEvaluator> evaluator,
  const bool is2D,
  const bool keep2FunctionalCrosslinkers,
  const bool removePrimaryLoops,
  const bool assumeBoxLargeEnough)
{
  MEHPNetwork net = MEHPNetwork::fromUniverseWithRandomEntanglements(
    universe,
    nrOfEntanglementsToSample,
    upperSamplingCutoff,
    lowerSamplingCutoff,
    minNrOfEntanglements,
    sameStrandCutoff,
    seed,
    crossLinkerType,
    entanglementMode,
    ignoreCrosslinks,
    filteringMode,
    keep2FunctionalCrosslinkers,
    removePrimaryLoops,
    assumeBoxLargeEnough);
  return MEHPSimulator(
    std::move(net), std::move(evaluator), is2D, crossLinkerType);
}

void
MEHPSimulator::setForceEvaluator(std::shared_ptr<MEHPForceEvaluator> evaluator)
{
  INVALIDARG_EXP_IFN(evaluator != nullptr, "Force evaluator cannot be null.");
  this->forceEvaluator = std::move(evaluator);
}

void
MEHPSimulator::configMeanBondLength(const double meanBondLength)
{
  INVALIDARG_EXP_IFN(std::isfinite(meanBondLength) && meanBondLength > 0.0,
                     "Mean bond length must be positive and finite.");
  this->network.defaultBondLength = meanBondLength;
  this->network.defaultR02 = meanBondLength * meanBondLength;
}

void
MEHPSimulator::configMeanSquaredBondLength(const double r02)
{
  INVALIDARG_EXP_IFN(std::isfinite(r02) && r02 > 0.0,
                     "Mean squared bond length must be positive and finite.");
  this->network.defaultR02 = r02;
  this->network.defaultBondLength = std::sqrt(r02);
}

void
MEHPSimulator::configAssumeBoxLargeEnough(const bool assume)
{
  this->network.assumeBoxLargeEnough = assume;
}

void
MEHPSimulator::configAssumeNetworkIsComplete(const bool assume)
{
  this->network.assumeComplete = assume;
}

void
MEHPSimulator::setIs2D(const bool newIs2D)
{
  this->is2D = newIs2D;
  this->enforce2DInvariant();
}

void
MEHPSimulator::deformTo(const pylimer_tools::entities::Box& targetBox)
{
  this->network.deformTo(targetBox, this->currentDisplacements);
  this->enforce2DInvariant();
}

size_t
MEHPSimulator::addSlipLinks(
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
    entanglements,
  const bool clampAlpha)
{
  const size_t added = this->network.addSlipLinks(
    entanglements, &this->currentDisplacements, clampAlpha);
  this->enforce2DInvariant();
  return added;
}

size_t
MEHPSimulator::addSlipLinks(const std::vector<size_t>& strandIdx1,
                            const std::vector<size_t>& strandIdx2,
                            const Eigen::VectorXd& x,
                            const Eigen::VectorXd& y,
                            const Eigen::VectorXd& z,
                            const std::vector<double>& alpha1,
                            const std::vector<double>& alpha2,
                            const bool clampAlpha)
{
  const size_t added = this->network.addSlipLinks(strandIdx1,
                                                  strandIdx2,
                                                  x,
                                                  y,
                                                  z,
                                                  alpha1,
                                                  alpha2,
                                                  &this->currentDisplacements,
                                                  clampAlpha);
  this->enforce2DInvariant();
  return added;
}

size_t
MEHPSimulator::addSlipLinks(const std::vector<size_t>& strandIdx1,
                            const std::vector<size_t>& strandIdx2,
                            const Eigen::VectorXd& x,
                            const Eigen::VectorXd& y,
                            const Eigen::VectorXd& z,
                            const bool clampAlpha)
{
  const size_t added = this->network.addSlipLinks(
    strandIdx1, strandIdx2, x, y, z, &this->currentDisplacements, clampAlpha);
  this->enforce2DInvariant();
  return added;
}

size_t
MEHPSimulator::randomlyAddSlipLinks(const size_t nrOfEntanglementsToSample,
                                    const double cutoff,
                                    const size_t minNrOfEntanglements,
                                    const double sameStrandCutoff,
                                    const std::string& seed,
                                    const bool clampAlpha)
{
  const size_t added =
    this->network.randomlyAddSlipLinks(nrOfEntanglementsToSample,
                                       cutoff,
                                       minNrOfEntanglements,
                                       sameStrandCutoff,
                                       this->crossLinkerType,
                                       seed,
                                       &this->currentDisplacements,
                                       clampAlpha);
  this->enforce2DInvariant();
  return added;
}

size_t
MEHPSimulator::breakTooLongStrands(const double breakingLength)
{
  return this->network.breakTooLongStrands(
    this->currentDisplacements, breakingLength, this->is2D);
}

size_t
MEHPSimulator::removeInactiveLinks(const double tolerance)
{
  return this->network.removeInactiveLinks(
    this->currentDisplacements, tolerance, this->is2D);
}

size_t
MEHPSimulator::unlinkBifunctionalLinks(const bool entanglementsOnly)
{
  return this->network.unlinkBifunctionalLinks(this->currentDisplacements,
                                               entanglementsOnly);
}

size_t
MEHPSimulator::simplifyNetwork(const StructureSimplificationMode mode,
                               const double tolerance,
                               const double breakingLength)
{
  return this->network.simplify(
    this->currentDisplacements, mode, tolerance, this->is2D, breakingLength);
}

MEHPSolveResult
MEHPSimulator::run(const MEHPSolver& solver,
                   const MEHPSolveCallbacks& callbacks)
{
  RUNTIME_EXP_IFN(this->forceEvaluator != nullptr,
                  "Cannot run simulation with null force evaluator.");

  struct SolveResultGuard
  {
    MEHPSolveResult& target;
    const MEHPSolveResult prevResult;
    bool active = true;

    SolveResultGuard(MEHPSolveResult& targetIn,
                     const MEHPSolveResult& prevResultIn)
      : target(targetIn)
      , prevResult(prevResultIn)
    {
    }

    ~SolveResultGuard()
    {
      if (this->active) {
        this->target = this->prevResult;
      }
    }

    SolveResultGuard(const SolveResultGuard&) = delete;
    SolveResultGuard& operator=(const SolveResultGuard&) = delete;
  };

  const MEHPSolveResult prevResult = this->lastSolveResult;
  SolveResultGuard resultGuard(this->lastSolveResult, prevResult);
  this->lastSolveResult = MEHPSolveResult{};
  if (const SlipLinkRelaxationSolver* const slipSolver =
        dynamic_cast<const SlipLinkRelaxationSolver*>(&solver);
      slipSolver != nullptr) {
    this->lastSolveResult.oneOverSpringPartitionUpperLimitUsed =
      slipSolver->getConfig().oneOverSpringPartitionUpperLimit;
  }

  const bool shouldHandleOutputs = this->hasOutputsOrRestart();
  std::optional<ScopedOutputSession> outputSession;
  if (shouldHandleOutputs) {
    outputSession.emplace(*this);
  }

  std::optional<size_t> lastEmittedStep;
  MEHPSolveCallbacks wrappedCallbacks = callbacks;
  wrappedCallbacks.onStep = [this,
                             &callbacks,
                             shouldHandleOutputs,
                             &lastEmittedStep](const size_t step) {
    this->lastSolveResult.nrOfIterations = step;
    if (shouldHandleOutputs) {
      this->handleOutput(static_cast<long int>(step));
      lastEmittedStep = step;
    }
    if (callbacks.onStep) {
      callbacks.onStep(step);
    }
  };

  this->lastSolveResult = solver.solve(this->network,
                                       this->currentDisplacements,
                                       *this->forceEvaluator,
                                       this->is2D,
                                       wrappedCallbacks);
  resultGuard.active = false;
  this->simulationHasRun = true;
  if (shouldHandleOutputs &&
      (!lastEmittedStep.has_value() ||
       *lastEmittedStep != this->lastSolveResult.nrOfIterations)) {
    this->handleOutput(
      static_cast<long int>(this->lastSolveResult.nrOfIterations));
  }
  return this->lastSolveResult;
}

MEHPSolveResult
MEHPSimulator::run(const MEHPLinearSolverConfig& config,
                   const MEHPSolveCallbacks& callbacks)
{
  const LinearSystemMEHPSolver solver(config);
  return this->run(solver, callbacks);
}

MEHPSolveResult
MEHPSimulator::run(const MEHPSlipLinkSolverConfig& config,
                   const MEHPSolveCallbacks& callbacks)
{
  const SlipLinkRelaxationSolver solver(config);
  return this->run(solver, callbacks);
}

MEHPSolveResult
MEHPSimulator::run(const MEHPNonlinearSolverConfig& config,
                   const MEHPSolveCallbacks& callbacks)
{
  const NonlinearOptimizationSolver solver(config);
  return this->run(solver, callbacks);
}

MEHPSolveResult
MEHPSimulator::run(const MEHPSolveCallbacks& callbacks)
{
  RUNTIME_EXP_IFN(this->forceEvaluator != nullptr,
                  "Cannot run simulation with null force evaluator.");
  if (this->forceEvaluator->isLinear()) {
    const MEHPLinearSolverConfig linearConfig{};
    return this->run(linearConfig, callbacks);
  }
  const MEHPNonlinearSolverConfig nonlinearConfig{};
  return this->run(nonlinearConfig, callbacks);
}

void
MEHPSimulator::setCurrentDisplacements(const Eigen::VectorXd& newDisplacements)
{
  INVALIDARG_EXP_IFN(newDisplacements.size() ==
                       static_cast<Eigen::Index>(3 * this->network.nrOfLinks),
                     "Displacement vector size must equal 3 * nrOfLinks.");
  INVALIDARG_EXP_IFN(newDisplacements.allFinite(),
                     "Displacement vector must contain only finite values.");
  this->currentDisplacements = newDisplacements;
  this->enforce2DInvariant();
}

double
MEHPSimulator::getAverageSpringLength() const
{
  if (this->network.nrOfSprings == 0) {
    return 0.0;
  }
  return this->getSpringLengths().mean();
}

size_t
MEHPSimulator::getNrOfActiveNodes(const double tolerance) const
{
  return static_cast<size_t>(
    this->network
      .findActiveNodes(this->currentDisplacements, tolerance, this->is2D)
      .count());
}

size_t
MEHPSimulator::getNrOfActiveSprings(const double tolerance) const
{
  return static_cast<size_t>(
    this->network
      .findActiveSprings(this->currentDisplacements, tolerance, this->is2D)
      .count());
}

size_t
MEHPSimulator::getNrOfActiveStrands(const double tolerance) const
{
  return static_cast<size_t>(
    this->network
      .findActiveStrands(this->currentDisplacements, tolerance, this->is2D)
      .count());
}

bool
MEHPSimulator::usesClampedContourLengths() const
{
  return detail::usesClampedContourLengths(
    this->forceEvaluator.get(),
    this->lastSolveResult.oneOverSpringPartitionUpperLimitUsed);
}

double
MEHPSimulator::getEnergy() const
{
  RUNTIME_EXP_IFN(this->forceEvaluator != nullptr,
                  "Force evaluator cannot be null.");
  const Eigen::VectorXd springVectors = this->getSpringVectors();
  if (this->usesClampedContourLengths()) {
    return detail::computeClampedHookeanEnergy(
      this->network,
      springVectors,
      this->forceEvaluator->getKappa(),
      this->lastSolveResult.oneOverSpringPartitionUpperLimitUsed);
  }
  return this->forceEvaluator->evaluateNetworkEnergyAndGradient(
    this->network, springVectors, this->is2D, nullptr);
}

Eigen::VectorXd
MEHPSimulator::getResiduals() const
{
  RUNTIME_EXP_IFN(this->forceEvaluator != nullptr,
                  "Force evaluator cannot be null.");
  if (this->usesClampedContourLengths()) {
    Eigen::VectorXd forces;
    detail::computeClampedHookeanForces(
      this->network,
      this->currentDisplacements,
      this->forceEvaluator->getKappa(),
      this->is2D,
      this->lastSolveResult.oneOverSpringPartitionUpperLimitUsed,
      forces);
    return forces;
  }
  const Eigen::VectorXd springVectors = this->getSpringVectors();
  Eigen::VectorXd grad(static_cast<Eigen::Index>(3 * this->network.nrOfLinks));
  (void)this->forceEvaluator->evaluateNetworkEnergyAndGradient(
    this->network, springVectors, this->is2D, grad.data());
  grad = -grad;
  return grad;
}

double
MEHPSimulator::getResidualNorm() const
{
  if (this->network.nrOfLinks == 0 || this->network.nrOfSprings == 0) {
    return 0.0;
  }
  return this->getResiduals().norm();
}

Eigen::Matrix3d
MEHPSimulator::getStressTensor() const
{
  RUNTIME_EXP_IFN(this->forceEvaluator != nullptr,
                  "Force evaluator cannot be null.");
  if (this->network.nrOfSprings == 0) {
    return Eigen::Matrix3d::Zero();
  }
  if (this->usesClampedContourLengths()) {
    return this->network.evaluateStressTensor(
      this->currentDisplacements,
      this->forceEvaluator->getKappa(),
      this->is2D,
      this->lastSolveResult.oneOverSpringPartitionUpperLimitUsed);
  }
  const Eigen::VectorXd springVectors = this->getSpringVectors();
  return this->forceEvaluator->evaluateStressTensor(
    this->network, springVectors, this->network.vol, this->is2D);
}

double
MEHPSimulator::getPressure() const
{
  return this->getStressTensor().trace() / 3.0;
}

Eigen::VectorXd
MEHPSimulator::getBondLengths() const
{
  return this->getSpringLengths();
}

Eigen::VectorXd
MEHPSimulator::getCoordinates() const
{
  return this->network.coordinates + this->currentDisplacements;
}

double
MEHPSimulator::getCurrentTime(const double /*currentStep*/) const
{
  return static_cast<double>(this->lastSolveResult.nrOfIterations);
}

double
MEHPSimulator::getTemperature() const
{
  std::cerr << "Warning: Temperature is not a reasonable metric for this "
               "type of computation."
            << std::endl;
  return 0.0;
}

} // namespace pylimer_tools::sim::mehp
