#ifndef MEHP_SIMULATOR_H
#define MEHP_SIMULATOR_H

#include "../entities/Box.h"
#include "../entities/Universe.h"
#include "../topo/EntanglementDetector.h"
#include "../utils/utilityMacros.h"
#include "./MEHPForceEvaluator.h"
#include "./MEHPNetwork.h"
#include "./MEHPSolver.h"
#include "./MEHPUtilityStructures.h"
#include "./OutputSupportingSimulation.h"
#include <Eigen/Dense>
#include <cstddef>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef CEREALIZABLE
#include "../entities/UniverseSerialization.h"
#include "../utils/CerealUtils.h"
#include <cereal/access.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/memory.hpp>
#endif

namespace pylimer_tools::sim::mehp {

/**
 * @brief Unified Mechanical Equilibrium of Heterogeneous Polymers (MEHP)
 * simulator coordinating a canonical @ref MEHPNetwork, a stateless
 * @ref MEHPForceEvaluator, and an interchangeable @ref MEHPSolver strategy.
 */
class MEHPSimulator final
  : public pylimer_tools::sim::OutputSupportingSimulation
{
private:
#ifdef CEREALIZABLE
  MEHPSimulator() = default;
  friend class cereal::access;
#endif

  MEHPNetwork network;
  Eigen::VectorXd currentDisplacements;
  std::shared_ptr<MEHPForceEvaluator> forceEvaluator =
    std::make_shared<HookeanForceEvaluator>(1.0);
  bool is2D = false;
  int crossLinkerType = 2;
  MEHPSolveResult lastSolveResult;
  bool simulationHasRun = false;

  void initializeAfterNetworkConstruction();
  void enforce2DInvariant();

  /**
   * @brief Whether the last solver clamped the contour lengths of partial
   * springs, such that observables must do so, too.
   */
  [[nodiscard]] bool usesClampedContourLengths() const;
  void validateDeserializedState() const;

public:
  // ===========================================================================
  // Constructors & Factories
  // ===========================================================================

  /**
   * @brief Construct a simulator by copying an existing @ref MEHPNetwork.
   *
   * @param net Canonical polymer network.
   * @param evaluator Force evaluator (defaults to @ref HookeanForceEvaluator
   *        with stiffness 1.0 when null).
   * @param is2D If true, constrain z-coordinates and z-displacements to zero.
   * @param crossLinkerType Atom type identifying crosslinker beads for
   *        random slip-link sampling.
   */
  explicit MEHPSimulator(
    const MEHPNetwork& net,
    std::shared_ptr<MEHPForceEvaluator> evaluator = nullptr,
    bool is2D = false,
    int crossLinkerType = 2);

  /**
   * @brief Construct a simulator by moving an existing @ref MEHPNetwork.
   *
   * @param net Canonical polymer network moved into the simulator.
   * @param evaluator Force evaluator (defaults to @ref HookeanForceEvaluator
   *        with stiffness 1.0 when null).
   * @param is2D If true, constrain z-coordinates and z-displacements to zero.
   * @param crossLinkerType Atom type identifying crosslinker beads for
   *        random slip-link sampling.
   */
  explicit MEHPSimulator(
    MEHPNetwork&& net,
    std::shared_ptr<MEHPForceEvaluator> evaluator = nullptr,
    bool is2D = false,
    int crossLinkerType = 2);

  /**
   * @brief Construct a simulator from an atomistic @ref Universe.
   *
   * @param universe Atomistic polymer Universe.
   * @param entanglements Optional pre-sampled atom-pair entanglements.
   * @param crossLinkerType Atom type identifying crosslinker beads.
   * @param entanglementMode Entanglement representation mode.
   * @param evaluator Force evaluator (defaults to Hookean when null).
   * @param is2D If true, constrain z-coordinates and z-displacements to zero.
   * @param keep2FunctionalCrosslinkers Keep degree-2 crosslinkers as explicit
   *        network nodes.
   * @param removePrimaryLoops Remove polymer primary loops upon construction.
   * @param assumeBoxLargeEnough Assume box large enough for minimum-image PBC.
   */
  explicit MEHPSimulator(
    const pylimer_tools::entities::Universe& universe,
    const pylimer_tools::topo::entanglement_detection::AtomPairEntanglements&
      entanglements = {},
    int crossLinkerType = 2,
    EntanglementMode entanglementMode = EntanglementMode::MERGED_LINKS,
    std::shared_ptr<MEHPForceEvaluator> evaluator = nullptr,
    bool is2D = false,
    bool keep2FunctionalCrosslinkers = false,
    bool removePrimaryLoops = false,
    bool assumeBoxLargeEnough = false);

  /**
   * @brief Construct a simulator from a @ref Box and coarse-grained
   * @ref CrosslinkerUniverse.
   *
   * @param box Simulation box.
   * @param cu Crosslinker & strand representation.
   * @param entanglements Optional pre-sampled strand-pair entanglements.
   * @param crossLinkerType Atom type identifying crosslinkers.
   * @param entanglementMode Entanglement representation mode.
   * @param evaluator Force evaluator (defaults to Hookean when null).
   * @param is2D If true, constrain z-coordinates and z-displacements to zero.
   * @param removeDanglingChains Omit dangling chains when true.
   * @param includeFreeChains Include free chains also with
   * EntanglementMode::NONE.
   * @param removePrimaryLoops Remove polymer primary loops upon construction.
   * @param assumeBoxLargeEnough Assume box large enough for minimum-image PBC.
   */
  MEHPSimulator(
    const pylimer_tools::entities::Box& box,
    const CrosslinkerUniverse& cu,
    const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
      entanglements = {},
    int crossLinkerType = 2,
    EntanglementMode entanglementMode = EntanglementMode::MERGED_LINKS,
    std::shared_ptr<MEHPForceEvaluator> evaluator = nullptr,
    bool is2D = false,
    bool removeDanglingChains = false,
    bool includeFreeChains = false,
    bool removePrimaryLoops = false,
    bool assumeBoxLargeEnough = false);

  /**
   * @brief Sample random entanglements on an atomistic @ref Universe and
   * construct an @ref MEHPSimulator.
   */
  [[nodiscard]] static MEHPSimulator constructWithRandomEntanglements(
    const pylimer_tools::entities::Universe& universe,
    size_t nrOfEntanglementsToSample,
    double upperSamplingCutoff,
    double lowerSamplingCutoff = 0.0,
    size_t minNrOfEntanglements = 0,
    double sameStrandCutoff = DEFAULT_SAME_STRAND_CUTOFF,
    const std::string& seed = "",
    int crossLinkerType = 2,
    EntanglementMode entanglementMode = EntanglementMode::MERGED_LINKS,
    bool ignoreCrosslinks = true,
    pylimer_tools::topo::entanglement_detection::EntanglementFilteringMode
      filteringMode = pylimer_tools::topo::entanglement_detection::
        EntanglementFilteringMode::NONE,
    std::shared_ptr<MEHPForceEvaluator> evaluator = nullptr,
    bool is2D = false,
    bool keep2FunctionalCrosslinkers = false,
    bool removePrimaryLoops = false,
    bool assumeBoxLargeEnough = false);

  // ===========================================================================
  // Configuration & Mutators
  // ===========================================================================

  /**
   * @brief Replace the constitutive force evaluator (must be non-null).
   */
  void setForceEvaluator(std::shared_ptr<MEHPForceEvaluator> evaluator);

  /**
   * @brief Return the active constitutive force evaluator.
   */
  [[nodiscard]] std::shared_ptr<MEHPForceEvaluator> getForceEvaluator() const
  {
    return this->forceEvaluator;
  }

  /**
   * @brief Set the default bond length \f$b_0 > 0\f$ and update
   * `defaultR02` to \f$b_0^2\f$.
   *
   * @throws std::invalid_argument if @p meanBondLength is non-finite or <= 0.
   */
  void configMeanBondLength(double meanBondLength);

  /**
   * @brief Set the default mean-squared bond length \f$b_0^2 > 0\f$ and update
   * `defaultBondLength` to \f$\sqrt{b_0^2}\f$.
   *
   * @throws std::invalid_argument if @p r02 is non-finite or <= 0.
   */
  void configMeanSquaredBondLength(double r02);

  /**
   * @brief Configure minimum-image PBC evaluation (`assumeBoxLargeEnough`).
   */
  void configAssumeBoxLargeEnough(bool assume = true);

  /**
   * @brief Configure whether the network represents the complete polymer
   * system (`assumeComplete`) when inferring total atom counts.
   */
  void configAssumeNetworkIsComplete(bool assume = true);

  /**
   * @brief Toggle 2D mode; when enabled, zeroes z-coordinates and
   * z-displacements.
   */
  void setIs2D(bool newIs2D);

  /**
   * @brief Return whether the simulator operates in 2D mode.
   */
  [[nodiscard]] bool getIs2D() const { return this->is2D; }

  /**
   * @brief Affinely deform the network and current displacements to
   * @p targetBox, enforcing the 2D invariant when `is2D` is active.
   */
  void deformTo(const pylimer_tools::entities::Box& targetBox);

  /**
   * @brief Insert merged slip-links from @p entanglements, enforcing the 2D
   * invariant when `is2D` is active.
   */
  size_t addSlipLinks(
    const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
      entanglements,
    bool clampAlpha = false);

  /**
   * @brief Insert merged slip-links at explicit fractional positions,
   * enforcing the 2D invariant when `is2D` is active.
   */
  size_t addSlipLinks(const std::vector<size_t>& strandIdx1,
                      const std::vector<size_t>& strandIdx2,
                      const Eigen::VectorXd& x,
                      const Eigen::VectorXd& y,
                      const Eigen::VectorXd& z,
                      const std::vector<double>& alpha1,
                      const std::vector<double>& alpha2,
                      bool clampAlpha = false);

  /**
   * @brief Insert merged slip-links at strand midpoints (alpha = 0.5),
   * enforcing the 2D invariant when `is2D` is active.
   */
  size_t addSlipLinks(const std::vector<size_t>& strandIdx1,
                      const std::vector<size_t>& strandIdx2,
                      const Eigen::VectorXd& x,
                      const Eigen::VectorXd& y,
                      const Eigen::VectorXd& z,
                      bool clampAlpha = false);

  /**
   * @brief Randomly sample and insert slip-links on the current network,
   * enforcing the 2D invariant when `is2D` is active.
   */
  size_t randomlyAddSlipLinks(
    size_t nrOfEntanglementsToSample,
    double cutoff = 2.0,
    size_t minNrOfEntanglements = 0,
    double sameStrandCutoff = DEFAULT_SAME_STRAND_CUTOFF,
    const std::string& seed = "",
    bool clampAlpha = false);

  /**
   * @brief Break and remove strands exceeding @p breakingLength.
   */
  size_t breakTooLongStrands(double breakingLength);

  /**
   * @brief Remove inactive springs, unlink bifunctional links, and prune
   * zero-functional links.
   */
  size_t removeInactiveLinks(double tolerance = 1e-6);

  /**
   * @brief Merge consecutive springs passing through bifunctional links.
   */
  size_t unlinkBifunctionalLinks(bool entanglementsOnly = false);

  /**
   * @brief Run iterative topology simplification until convergence.
   */
  size_t simplifyNetwork(StructureSimplificationMode mode,
                         double tolerance = 1e-6,
                         double breakingLength = -1.0);

  // ===========================================================================
  // Unified Solver Execution
  // ===========================================================================

  /**
   * @brief Execute mechanical equilibrium solving using the provided
   * @ref MEHPSolver strategy and optional callbacks.
   */
  MEHPSolveResult run(const MEHPSolver& solver,
                      const MEHPSolveCallbacks& callbacks = {});

  /**
   * @brief Execute @ref LinearSystemMEHPSolver with the given configuration.
   */
  MEHPSolveResult run(const MEHPLinearSolverConfig& config,
                      const MEHPSolveCallbacks& callbacks = {});

  /**
   * @brief Execute @ref SlipLinkRelaxationSolver with the given configuration.
   */
  MEHPSolveResult run(const MEHPSlipLinkSolverConfig& config,
                      const MEHPSolveCallbacks& callbacks = {});

  /**
   * @brief Execute @ref NonlinearOptimizationSolver with the given
   * configuration.
   */
  MEHPSolveResult run(const MEHPNonlinearSolverConfig& config,
                      const MEHPSolveCallbacks& callbacks = {});

  /**
   * @brief Auto-select and run the default linear or nonlinear solver based on
   * `forceEvaluator->isLinear()`.
   */
  MEHPSolveResult run(const MEHPSolveCallbacks& callbacks = {});

  // ===========================================================================
  // Network & Diagnostic Getters
  // ===========================================================================

  /**
   * @brief Return a const reference to the underlying @ref MEHPNetwork.
   */
  [[nodiscard]] const MEHPNetwork& getNetwork() const { return this->network; }

  /**
   * @brief Return a const reference to the current link displacements
   * (`3 * nrOfLinks`).
   */
  [[nodiscard]] const Eigen::VectorXd& getCurrentDisplacements() const
  {
    return this->currentDisplacements;
  }

  /**
   * @brief Replace the current link displacements (validating size and
   * finiteness, and enforcing the 2D invariant when `is2D` is active).
   */
  void setCurrentDisplacements(const Eigen::VectorXd& newDisplacements);

  /**
   * @brief Return a const reference to the initial link coordinates
   * (`3 * nrOfLinks`).
   */
  [[nodiscard]] const Eigen::VectorXd& getInitialCoordinates() const
  {
    return this->network.coordinates;
  }

  /**
   * @brief Evaluate flattened spring end-to-end vectors (`3 * nrOfSprings`).
   */
  [[nodiscard]] Eigen::VectorXd getSpringVectors() const
  {
    return this->network.evaluateSpringVectors(this->currentDisplacements,
                                               this->is2D);
  }

  /**
   * @brief Evaluate Euclidean lengths of all springs (`nrOfSprings`).
   */
  [[nodiscard]] Eigen::VectorXd getSpringLengths() const
  {
    return this->network.evaluateSpringLengths(this->currentDisplacements,
                                               this->is2D);
  }

  /**
   * @brief Return the mean Euclidean spring length (0.0 for empty networks).
   */
  [[nodiscard]] double getAverageSpringLength() const;

  /**
   * @brief Return a const reference to per-spring contour lengths.
   */
  [[nodiscard]] const Eigen::VectorXd& getSpringContourLength() const
  {
    return this->network.springContourLength;
  }

  /**
   * @brief Return a const reference to per-spring contour partitions.
   */
  [[nodiscard]] const Eigen::VectorXd& getSpringPartitions() const
  {
    return this->network.springPartitions;
  }

  /**
   * @brief Return a const reference to per-strand total contour lengths.
   */
  [[nodiscard]] const Eigen::VectorXd& getStrandContourLength() const
  {
    return this->network.strandContourLength;
  }

  /**
   * @brief Return the mean spring contour length.
   */
  [[nodiscard]] double getAverageContourLength() const
  {
    return this->network.meanSpringContourLength;
  }

  /**
   * @brief Return total number of links (nodes plus interior entanglements).
   */
  [[nodiscard]] size_t getNrOfLinks() const { return this->network.nrOfLinks; }

  /**
   * @brief Return number of non-entanglement nodes.
   */
  [[nodiscard]] size_t getNrOfNodes() const { return this->network.nrOfNodes; }

  /**
   * @brief Return number of polymer and coupling strands.
   */
  [[nodiscard]] size_t getNrOfStrands() const
  {
    return this->network.nrOfStrands;
  }

  /**
   * @brief Return number of constitutive springs.
   */
  [[nodiscard]] size_t getNrOfSprings() const
  {
    return this->network.nrOfSprings;
  }

  /**
   * @brief Count elastically active non-entanglement nodes.
   */
  [[nodiscard]] size_t getNrOfActiveNodes(double tolerance = 1e-3) const;

  /**
   * @brief Count elastically active springs.
   */
  [[nodiscard]] size_t getNrOfActiveSprings(double tolerance = 1e-3) const;

  /**
   * @brief Count elastically active strands.
   */
  [[nodiscard]] size_t getNrOfActiveStrands(double tolerance = 1e-3) const;

  /**
   * @brief Reconstruct a coarse-grained @ref Universe of crosslinker nodes.
   */
  [[nodiscard]] pylimer_tools::entities::Universe getCrosslinkerVerse() const
  {
    return this->network.getCrosslinkerVerse(this->currentDisplacements);
  }

  /**
   * @brief Return the default mean-squared bond length \f$b_0^2\f$.
   */
  [[nodiscard]] double getDefaultR0Square() const
  {
    return this->network.defaultR02;
  }

  /**
   * @brief Return the default bond length \f$b_0\f$.
   */
  [[nodiscard]] double getDefaultBondLength() const
  {
    return this->network.defaultBondLength;
  }

  /**
   * @brief Validate network dimensions, index mappings, and invariants.
   */
  void validateNetwork() const
  {
    this->network.validate(this->currentDisplacements);
  }

  /**
   * @brief Return diagnostic summary from the most recent solver execution.
   */
  [[nodiscard]] const MEHPSolveResult& getLastSolveResult() const
  {
    return this->lastSolveResult;
  }

  /**
   * @brief Return the exit reason from the most recent solver execution.
   */
  [[nodiscard]] ExitReason getExitReason() const
  {
    return this->lastSolveResult.exitReason;
  }

  /**
   * @brief Return iteration count from the most recent solver execution.
   */
  [[nodiscard]] size_t getNrOfIterations() const
  {
    return this->lastSolveResult.nrOfIterations;
  }

  /**
   * @brief Return whether at least one solver run has completed.
   */
  [[nodiscard]] bool getSimulationHasRun() const
  {
    return this->simulationHasRun;
  }

  // ===========================================================================
  // Physical & Topological Observables
  // ===========================================================================

  /**
   * @brief Evaluate total network elastic energy.
   *
   * Contour lengths are clamped as in @ref getStressTensor().
   */
  [[nodiscard]] double getEnergy() const;

  /**
   * @brief Evaluate nodal force residuals \f$-\partial E / \partial
   * \mathbf{u}\f$.
   *
   * Contour lengths are clamped as in @ref getStressTensor().
   */
  [[nodiscard]] Eigen::VectorXd getResiduals() const;

  /**
   * @brief Evaluate Euclidean norm of @ref getResiduals().
   */
  [[nodiscard]] double getResidualNorm() const;

  /**
   * @brief Evaluate hydrostatic pressure
   * \f$\frac{1}{3}\operatorname{tr}(\boldsymbol{\sigma})\f$.
   *
   * When using @ref HookeanForceEvaluator after a clamped slip-link solve,
   * applies the solver's `oneOverSpringPartitionUpperLimitUsed` partition clamp
   * identically to @ref getStressTensor().
   */
  [[nodiscard]] double getPressure() const;

  /**
   * @brief Compute per-spring topological Gamma factors.
   */
  [[nodiscard]] Eigen::VectorXd getGammaFactors(double b02 = -1.0) const
  {
    return this->network.getGammaFactors(
      this->currentDisplacements, b02, this->is2D);
  }

  /**
   * @brief Compute per-spring directional Gamma factors along @p dir.
   */
  [[nodiscard]] Eigen::VectorXd getGammaFactorsInDir(
    pylimer_tools::entities::Axis dir,
    double b02 = -1.0) const
  {
    return this->network.getGammaFactorsInDir(
      this->currentDisplacements, b02, dir, this->is2D);
  }

  /**
   * @brief Compute the average topological Gamma factor.
   */
  [[nodiscard]] double getGammaFactor(double b02 = -1.0,
                                      int nrOfChains = -1) const
  {
    return this->network.getGammaFactor(
      this->currentDisplacements, b02, nrOfChains, this->is2D);
  }

  /**
   * @brief Compute the soluble weight fraction.
   */
  [[nodiscard]] double getSolubleWeightFraction(double tolerance = 1e-3) const
  {
    return this->network.computeSolubleWeightFraction(
      this->currentDisplacements, tolerance, this->is2D);
  }

  /**
   * @brief Compute the dangling weight fraction.
   */
  [[nodiscard]] double getDanglingWeightFraction(double tolerance = 1e-3) const
  {
    return this->network.computeDanglingWeightFraction(
      this->currentDisplacements, tolerance, this->is2D);
  }

  /**
   * @brief Compute the elastically active weight fraction.
   */
  [[nodiscard]] double getActiveWeightFraction(double tolerance = 1e-3) const
  {
    return this->network.computeActiveWeightFraction(
      this->currentDisplacements, tolerance, this->is2D);
  }

  /**
   * @brief Compute effective active functionality keyed by original atom ID.
   */
  [[nodiscard]] std::unordered_map<long int, int>
  getEffectiveFunctionalityOfAtoms(double tolerance = 1e-3) const
  {
    return this->network.getEffectiveFunctionalityOfAtoms(
      this->currentDisplacements, tolerance, this->is2D);
  }

  /**
   * @brief Count total atoms in clusters connected to at least one active
   * strand.
   */
  [[nodiscard]] double countActiveClusteredAtoms(double tolerance = 1e-3) const
  {
    return this->network.countActiveClusteredAtoms(
      this->currentDisplacements, tolerance, this->is2D);
  }

  /**
   * @brief Return link indices of active non-entanglement nodes.
   */
  [[nodiscard]] std::vector<int> getIndicesOfActiveNodes(
    double tolerance = 1e-3) const
  {
    return this->network.getIndicesOfActiveNodes(
      this->currentDisplacements, tolerance, this->is2D);
  }

  /**
   * @brief Count interior entanglement links appearing multiple times on a
   * single strand.
   */
  [[nodiscard]] size_t getNumIntraChainSlipLinks() const
  {
    return this->network.getNumIntraChainSlipLinks();
  }

  // ===========================================================================
  // OutputSupportingSimulation Overrides
  // ===========================================================================

  double getCurrentTime(double currentStep) const override;
  double getTemperature() const override;
  double getGamma() const override { return this->getGammaFactor(-1.0, -1); }
  double getTimestep() const override { return 1.0; }
  double getVolume() const override { return this->network.vol; }
  double getResidual() const override { return this->getResidualNorm(); }

  /**
   * @brief Evaluate the \f$3 \times 3\f$ virial stress tensor.
   *
   * When using @ref HookeanForceEvaluator after a clamped slip-link solve,
   * applies the solver's `oneOverSpringPartitionUpperLimitUsed` partition clamp
   * (as do @ref getEnergy() and @ref getResiduals()). Custom or non-Hookean
   * evaluators always receive the unclamped network via
   * `forceEvaluator->evaluateStressTensor()`.
   */
  Eigen::Matrix3d getStressTensor() const override;
  Eigen::VectorXd getBondLengths() const override;
  Eigen::VectorXd getCoordinates() const override;
  long int getNumRelocations() const override
  {
    return this->lastSolveResult.nrOfRelocations;
  }
  long int getNumShifts() const override
  {
    return this->lastSolveResult.nrOfShifts;
  }
  long int getNumBondsToForm() const override { return 0; }
  size_t getNumAtoms() const override { return this->network.nrOfNodes; }
  size_t getNumBonds() const override { return this->network.nrOfStrands; }
  size_t getNumExtraAtoms() const override
  {
    return this->network.nrOfLinks - this->network.nrOfNodes;
  }
  size_t getNumExtraBonds() const override
  {
    return static_cast<size_t>(this->network.springIsEntanglement.count());
  }
  size_t getNumParticles() const override { return this->network.nrOfNodes; }

#ifdef CEREALIZABLE
  template<class Archive>
  void serialize(Archive& ar, std::uint32_t const /* version */)
  {
    ar(cereal::base_class<OutputSupportingSimulation>(this));
    ar(network,
       currentDisplacements,
       forceEvaluator,
       is2D,
       crossLinkerType,
       lastSolveResult,
       simulationHasRun);
  }

  void writeRestartFile(const std::string& filename) override
  {
    pylimer_tools::utils::serializeToFile<MEHPSimulator>(*this, filename);
  }

  [[nodiscard]] static MEHPSimulator readRestartFile(
    const std::string& filename)
  {
    MEHPSimulator res;
    pylimer_tools::utils::deserializeFromFile(res, filename);
    res.validateDeserializedState();
    return res;
  }

  [[nodiscard]] std::string serializeToString() const
  {
    return pylimer_tools::utils::serializeToString<MEHPSimulator>(*this);
  }

  [[nodiscard]] static MEHPSimulator constructFromString(const std::string& s)
  {
    MEHPSimulator res;
    std::string copy = s;
    pylimer_tools::utils::deserializeFromString(res, copy);
    res.validateDeserializedState();
    return res;
  }
#endif
};

} // namespace pylimer_tools::sim::mehp

#ifdef CEREALIZABLE
CEREAL_CLASS_VERSION(pylimer_tools::sim::mehp::MEHPSimulator, 2);
#endif

#endif // MEHP_SIMULATOR_H
