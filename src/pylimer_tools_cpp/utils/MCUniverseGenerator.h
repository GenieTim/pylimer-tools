#pragma once

#include "../entities/Atom.h"
#include "../entities/Box.h"
#include "../entities/EigenNeighbourList.h"
#include "../entities/Universe.h"
#include "../sim/MCSimulator.h"
#include "../sim/MEHPSimulator.h"
#include "../sim/MEHPUtilityStructures.h"
#include "../topo/EntanglementDetector.h"
#include "CrosslinkerUniverseStats.h"
#include "RandomWalker.h"
#include "StringUtils.h"
#include "VectorUtils.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#ifdef CEREALIZABLE
#include "../entities/UniverseSerialization.h"
#include "../utils/CerealUtils.h"
#include <cereal/access.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/polymorphic.hpp>
#endif

#include "utilityMacros.h"
#include <random>

namespace pylimer_tools::utils {

/// strand end that is not (yet) connected to a crosslink, but may be
constexpr long int UNCONNECTED = -1;
/// strand end that is never connected to anything
constexpr long int EMPTY_BACKGROUND = -2;

enum class BackTrackStatus
{
  STOP,
  TRACK_FORWARD,
  TRACK_BACKWARD,
};

/**
 * @brief How random positions are distributed in the box: independently and
 * uniformly (white noise), or spread apart from each other (blue noise,
 * Mitchell's best candidate algorithm)
 */
enum class PositionDistribution
{
  WHITE_NOISE,
  BLUE_NOISE,
};

using CrosslinkerUniverse = pylimer_tools::sim::mehp::CrosslinkerUniverse;

inline void
validateCInfinity(const double cInfinity)
{
  INVALIDARG_EXP_IFN(std::isfinite(cInfinity) && cInfinity > 0.0,
                     "cInfinity must be finite and positive.");
}

/**
 * @brief Provides the distance beyond which no partner is considered for a
 * strand with N bonds. A negative distance means no limit. Implementations must
 * be non-decreasing in N.
 */
class MaxDistanceProvider
{
public:
  virtual ~MaxDistanceProvider() = default;

  virtual double getMaxDistance(double N, double cInfinity = 1.) const = 0;
  [[nodiscard]] virtual std::unique_ptr<MaxDistanceProvider> clone() const = 0;
};

class LinearMaxDistanceProvider : public MaxDistanceProvider
{
private:
  double multiplier;

public:
  explicit LinearMaxDistanceProvider(const double mult = 1.)
    : multiplier(mult)
  {
  }

  double getMaxDistance(const double N,
                        const double /* cInfinity */ = 1.) const override
  {
    return N * this->multiplier;
  }

  [[nodiscard]] std::unique_ptr<MaxDistanceProvider> clone() const override
  {
    return std::make_unique<LinearMaxDistanceProvider>(this->multiplier);
  }

#ifdef CEREALIZABLE
  template<class Archive>
  void serialize(Archive& archive)
  {
    archive(multiplier);
  }
#endif
};

class ZScoreMaxDistanceProvider : public MaxDistanceProvider
{
private:
  double innerMultiplier;
  double stdMultiplier;

public:
  explicit ZScoreMaxDistanceProvider(const double stdMult = 3.,
                                     const double innerMult = 1.)
    : innerMultiplier(innerMult)
    , stdMultiplier(stdMult)
  {
  }

  double getMaxDistance(const double N,
                        const double cInfinity = 1.) const override
  {
    validateCInfinity(cInfinity);
    return this->stdMultiplier *
           std::sqrt(N * this->innerMultiplier * cInfinity);
  }

  double getStdMultiplier() const { return this->stdMultiplier; }
  double getInnerMultiplier() const { return this->innerMultiplier; }

  [[nodiscard]] std::unique_ptr<MaxDistanceProvider> clone() const override
  {
    return std::make_unique<ZScoreMaxDistanceProvider>(this->stdMultiplier,
                                                       this->innerMultiplier);
  }

#ifdef CEREALIZABLE
  template<class Archive>
  void serialize(Archive& archive)
  {
    archive(innerMultiplier, stdMultiplier);
  }
#endif
};

/**
 * @brief No distance limit: every partner search evaluates all candidates, i.e.
 * linking scales quadratically with the number of strands
 */
class NoMaxDistanceProvider : public MaxDistanceProvider
{
public:
  double getMaxDistance(const double /* N */,
                        const double /* cInfinity */ = 1.) const override
  {
    return -1.;
  }

  [[nodiscard]] std::unique_ptr<MaxDistanceProvider> clone() const override
  {
    return std::make_unique<NoMaxDistanceProvider>();
  }

#ifdef CEREALIZABLE
  template<class Archive>
  void serialize(Archive& archive)
  {
    // No data to serialize – but needed for Cereal
    // archive();
  }
#endif
};
}
#ifdef CEREALIZABLE
CEREAL_REGISTER_TYPE(pylimer_tools::utils::ZScoreMaxDistanceProvider);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
  pylimer_tools::utils::MaxDistanceProvider,
  pylimer_tools::utils::ZScoreMaxDistanceProvider);

CEREAL_REGISTER_TYPE(pylimer_tools::utils::LinearMaxDistanceProvider);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
  pylimer_tools::utils::MaxDistanceProvider,
  pylimer_tools::utils::LinearMaxDistanceProvider);

CEREAL_REGISTER_TYPE(pylimer_tools::utils::NoMaxDistanceProvider);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
  pylimer_tools::utils::MaxDistanceProvider,
  pylimer_tools::utils::NoMaxDistanceProvider);
#endif

namespace pylimer_tools::utils {
/**
 * @brief Value-semantic owning pointer for polymorphic types implementing
 *        `clone()`, enabling defaulted Rule-of-Five special members.
 */
template<typename T>
class ClonePtr
{
public:
  ClonePtr() = default;

  explicit ClonePtr(std::unique_ptr<T> ptr) noexcept
    : ptr_(std::move(ptr))
  {
  }

  ClonePtr(const ClonePtr& other)
    : ptr_(other.ptr_ ? other.ptr_->clone() : nullptr)
  {
  }

  ClonePtr(ClonePtr&& other) noexcept = default;

  ClonePtr& operator=(const ClonePtr& other)
  {
    if (this != &other) {
      this->ptr_ = other.ptr_ ? other.ptr_->clone() : nullptr;
    }
    return *this;
  }

  ClonePtr& operator=(ClonePtr&& other) noexcept = default;
  ~ClonePtr() = default;

  T& operator*() const { return *this->ptr_; }
  T* operator->() const noexcept { return this->ptr_.get(); }
  T* get() const noexcept { return this->ptr_.get(); }
  std::unique_ptr<T>& raw() noexcept { return this->ptr_; }
  const std::unique_ptr<T>& raw() const noexcept { return this->ptr_; }
  void reset(T* ptr = nullptr) noexcept { this->ptr_.reset(ptr); }
  void reset(std::unique_ptr<T> ptr) noexcept { this->ptr_ = std::move(ptr); }
  explicit operator bool() const noexcept
  {
    return static_cast<bool>(this->ptr_);
  }

private:
  std::unique_ptr<T> ptr_;
};

class MCUniverseGenerator
{
public:
  MCUniverseGenerator(const double Lx = 10.,
                      const double Ly = 10.,
                      const double Lz = 10.)
  {
    INVALIDARG_EXP_IFN(std::isfinite(Lx) && std::isfinite(Ly) &&
                         std::isfinite(Lz) && Lx > 0. && Ly > 0. && Lz > 0.,
                       "Box lengths must be positive and finite.");
    std::random_device rd{};
    this->maxDistanceProvider.reset(std::make_unique<NoMaxDistanceProvider>());
    this->rng = std::mt19937(rd());
    this->strandSeedRng = std::mt19937(rd());
    this->distX = std::uniform_real_distribution<double>(0.0, Lx);
    this->distY = std::uniform_real_distribution<double>(0.0, Ly);
    this->distZ = std::uniform_real_distribution<double>(0.0, Lz);
    this->box = pylimer_tools::entities::Box(Lx, Ly, Lz);
    this->setBeadDistance(0.965);
  }

  explicit MCUniverseGenerator(const pylimer_tools::entities::Box& box)
    : MCUniverseGenerator(box.getLx(), box.getLy(), box.getLz())
  {
    this->box = box;
  }

  MCUniverseGenerator(const MCUniverseGenerator&) = default;
  MCUniverseGenerator& operator=(const MCUniverseGenerator&) = default;
  MCUniverseGenerator(MCUniverseGenerator&&) = default;
  MCUniverseGenerator& operator=(MCUniverseGenerator&&) = default;
  ~MCUniverseGenerator() = default;

  void setSeed(const unsigned int seed)
  {
    this->rng.seed(seed);
    this->strandSeedRng.seed(seed ^ 0x9e3779b9U);
  }

  void setBeadDistance(double newBeadDistance, bool updateMeanSquared = true);

  double getConfiguredBeadDistance() const { return this->beadDistance; }

  void setMeanSquaredBeadDistance(double newMeanSquaredBeadDistance,
                                  bool updateMean = true);

  double getConfiguredMeanSquaredBeadDistance() const
  {
    return this->meanSquaredBeadDistance;
  }

  void configNrOfMCSteps(const size_t newNrOfMCSteps)
  {
    this->nMcSteps = newNrOfMCSteps;
  }

  void configChainEquilibrationMode(
    const pylimer_tools::sim::ChainEquilibrationMode mode)
  {
    this->chainEquilibrationMode = mode;
  }

  [[nodiscard]] pylimer_tools::sim::ChainEquilibrationMode
  getChainEquilibrationMode() const
  {
    return this->chainEquilibrationMode;
  }

  void configPrimaryLoopProbability(double newPrimaryLoopProbability);

  void configSecondaryLoopProbability(double newSecondaryLoopProbability);

  void disableMaxDistance();

  void useLinearMaxDistance(double newMultiplier);

  /**
   * @brief Limit partner searches to newStdMultiplier * sqrt(N *
   * innerMultiplier)
   *
   * @param newStdMultiplier
   * @param innerMultiplier if not given, the mean squared bead distance
   * configured at the time of this call
   */
  void useZScoreMaxDistance(
    double newStdMultiplier,
    std::optional<double> innerMultiplier = std::nullopt);

  void configMaxDistanceProvider(
    std::unique_ptr<MaxDistanceProvider> newMaxDistanceProvider);

  /**
   * @brief Get the Universe object after actually sampling strands' beads and
   * their positions.
   *
   * Atom coordinates are wrapped into the box, with image flags such that the
   * unwrapped coordinates are the generated ones.
   *
   * @return pylimer_tools::entities::Universe
   */
  pylimer_tools::entities::Universe getUniverse() const;

  /**
   * @brief Stream over strands in O(1) strand memory to compute realized bond
   * length statistics without constructing a Universe.
   */
  BondLengthStats computeBondLengthStats() const
  {
    return pylimer_tools::utils::computeBondLengthStats(
      this->box,
      this->simplifiedUniverse,
      static_cast<int>(this->nMcSteps),
      this->chainEquilibrationMode);
  }

  /**
   * @brief Stream over strands matching @p category to compute end-to-end
   * distance statistics without constructing a Universe.
   */
  EndToEndStats computeEndToEndStats(
    const StrandCategory category = StrandCategory::NETWORK_STRAND) const
  {
    return pylimer_tools::utils::computeEndToEndStats(
      this->box,
      this->simplifiedUniverse,
      category,
      static_cast<int>(this->nMcSteps),
      this->chainEquilibrationMode);
  }

  /**
   * @brief Count atoms per atom type without constructing a Universe.
   */
  std::map<int, int> countAtomTypes() const
  {
    return pylimer_tools::utils::countAtomTypes(this->simplifiedUniverse);
  }

  /**
   * @brief Count atoms per bond degree without constructing a Universe.
   */
  std::map<int, size_t> countAtomsByDegree() const
  {
    return pylimer_tools::utils::countAtomsByDegree(this->simplifiedUniverse);
  }

  /**
   * @brief Compute effective functionality (mean degree) per atom type without
   * constructing a Universe.
   */
  std::map<int, double> determineEffectiveFunctionalityPerType() const
  {
    return pylimer_tools::utils::determineEffectiveFunctionalityPerType(
      this->simplifiedUniverse);
  }

  /**
   * @brief Return the number of bonds for each strand matching @p category.
   */
  std::vector<int> computeStrandBondCounts(
    const StrandCategory category = StrandCategory::ALL) const
  {
    return pylimer_tools::utils::computeStrandBondCounts(
      this->simplifiedUniverse, category);
  }

  /**
   * @brief Add free atoms with a specified type and functionality for
   * possible crosslinking later
   *
   * @param coordinates
   * @param crosslinkerFunctionality
   * @param crossLinkerAtomType
   */
  void addCrosslinkersAt(const Eigen::VectorXd& coordinates,
                         int crosslinkerFunctionality = 4,
                         int crossLinkerAtomType = 2);

  /**
   * @brief Add free atoms with a specified type and functionality for
   * possible crosslinking later
   *
   * @param nrOfCrosslinkers
   * @param crosslinkerFunctionality
   * @param crossLinkerAtomType
   * @param positionDistribution
   */
  void addCrosslinkers(int nrOfCrosslinkers,
                       int crosslinkerFunctionality = 4,
                       int crossLinkerAtomType = 2,
                       PositionDistribution positionDistribution =
                         PositionDistribution::WHITE_NOISE);

  /**
   * @brief Add strands which contain crosslinks at random positions
   *
   * @param nrOfStrands
   * @param beadsPerStrand
   * @param functionalizationProbability the probability of each bead being a
   * crosslink
   * @param crosslinkerFunctionality the functionality of the crosslinkers,
   * excl. connections to the strand
   * @param crosslinkerAtomType
   * @param strandAtomType
   * @param positionDistribution
   */
  void addRandomlyFunctionalizedStrands(
    int nrOfStrands,
    const std::vector<int>& beadsPerStrand,
    double functionalizationProbability,
    int crosslinkerFunctionality = 4,
    int crosslinkerAtomType = 2,
    int strandAtomType = 1,
    PositionDistribution positionDistribution =
      PositionDistribution::WHITE_NOISE);

  /**
   * @brief Add strands which contain crosslinks at regularly spaced positions
   *
   * @param nrOfStrands
   * @param beadsPerStrand
   * @param spacingBetweenCrosslinks the number of beads between crosslinks
   * @param offsetToFirstCrosslink offset from start of strand to first
   * crosslink (0-based)
   * @param crosslinkerFunctionality the functionality of the crosslinkers,
   * excl. connections to the strand
   * @param crosslinkerAtomType
   * @param strandAtomType
   * @param positionDistribution
   */
  void addRegularlySpacedFunctionalizedStrands(
    int nrOfStrands,
    const std::vector<int>& beadsPerStrand,
    int spacingBetweenCrosslinks,
    int offsetToFirstCrosslink = 0,
    int crosslinkerFunctionality = 4,
    int crosslinkerAtomType = 2,
    int strandAtomType = 1,
    PositionDistribution positionDistribution =
      PositionDistribution::WHITE_NOISE);

  /**
   * @brief add strands with crosslinks as ends
   *
   * @param nrOfCrosslinkStrands
   * @param crosslinkerFunctionality incl. the connection to the strand
   * @param crosslinkerAtomType
   * @param beadsPerStrand excl. crosslinks
   * @param strandAtomType
   * @param positionDistribution
   */
  void addCrosslinkStrands(int nrOfCrosslinkStrands,
                           const std::vector<int>& beadsPerStrand,
                           int crosslinkerFunctionality = 4,
                           int crosslinkerAtomType = 2,
                           int strandAtomType = 1,
                           PositionDistribution positionDistribution =
                             PositionDistribution::WHITE_NOISE);

  /**
   * @brief Randomly distribute free "chains"
   *
   * @param nrOfSolventChains
   * @param chainLength
   * @param solventAtomType
   */
  void addSolventChains(int nrOfSolventChains,
                        int chainLength,
                        int solventAtomType = 3);

  /**
   * @brief Add multiple monofunctional strands with specified bead types,
   * link them to crosslinks
   *
   * @param nrOfStrands
   * @param beadsPerChains
   * @param strandAtomType
   */
  void addMonofunctionalStrands(int nrOfStrands,
                                const std::vector<int>& beadsPerChains,
                                int strandAtomType = 4);

  /**
   * @brief Add strands which only connect on one end to crosslinks
   *
   * @param nrOfStrands
   * @param chainLength
   * @param strandAtomType
   */
  void addMonofunctionalStrands(int nrOfStrands,
                                int chainLength,
                                int strandAtomType = 4);

  /**
   * @brief Register one strand with specified info
   *
   * @param beadsOfChain the nr of beads in the strand
   * @param strandAtomType the atom type of the beads in the strand
   * @param connectionFrom the `strandFrom` property of the strand
   * @param connectionTo the `strandTo` property of the strand
   */
  void addStrand(const int beadsOfChain,
                 const int strandAtomType = 1,
                 const long int connectionFrom = UNCONNECTED,
                 const long int connectionTo = UNCONNECTED);

  void addStrands(const int nrOfStrands,
                  const std::vector<int>& beadsPerChains,
                  const int strandAtomType = 1);

  void addStrands(const int nrOfStrands,
                  const int chainLength,
                  const int strandAtomType = 1)
  {
    INVALIDARG_EXP_IFN(nrOfStrands >= 0, "nrOfStrands must be non-negative.");
    INVALIDARG_EXP_IFN(chainLength >= 0, "chainLength must be non-negative.");
    const std::vector<int> chainLengths(static_cast<size_t>(nrOfStrands),
                                        chainLength);
    return this->addStrands(nrOfStrands, chainLengths, strandAtomType);
  }

  /**
   * @brief Link one strand end of one strand to a crosslink
   *
   * @param strandIdx
   */
  void linkStrand(const size_t strandIdx, const double cInfinity = 1.);

  void linkStrandTo(size_t strandIdx, size_t crosslinkIdx);

  /**
   * @brief Add strands, link them to the crosslinks, stop when the callback
   * says so
   *
   * The controller is called before every step with the number of remaining
   * steps. TRACK_BACKWARD undoes the latest step of this call (which may not
   * have linked anything, if no partner was found) and throws
   * std::invalid_argument if there is no step to undo.
   *
   * @param linkingController
   * @param cInfinity `C_\infty` for `<R_ee^2>_0` from `N` and `<b^2>`
   */
  void linkStrandsCallback(
    std::function<BackTrackStatus(const MCUniverseGenerator&, long int)>
      linkingController,
    double cInfinity = 1.);

  /**
   * @brief Add strands in between the crosslinkers, link them as appropriate
   *
   * @param targetCrossLinkerConversion "p", the target conversion of the
   * crosslinkers
   * @param cInfinity `C_\infty` for `<R_ee^2>_0` from `N` and `<b^2>`
   */
  void linkStrandsToConversion(const double targetCrossLinkerConversion,
                               const double cInfinity = 1.);

  /**
   * @brief Add strands in between the crosslinkers, link them as appropriate
   *
   * @param targetSolubleFraction "w_sol", the target soluble fraction
   * @param cInfinity `C_\infty` for `<R_ee^2>_0` from `N` and `<b^2>`
   */
  void linkStrandsToSolubleFraction(double targetSolubleFraction,
                                    double cInfinity = 1.);

  /**
   * @brief Remove a strand from the current state
   *
   * @param strandIdx
   */
  void removeStrand(size_t strandIdx);

  /**
   * @brief Remove a crosslink from the current state
   *
   * @param crosslinkIdx
   */
  void removeCrosslink(size_t crosslinkIdx);

  /**
   * @brief Remove several strands at once, in linear time
   *
   * @param toRemove one flag per strand
   */
  void removeStrands(const std::vector<bool>& toRemove);

  /**
   * @brief Remove several (unconnected) crosslinks at once, in linear time
   *
   * @param toRemove one flag per crosslink
   */
  void removeCrosslinks(const std::vector<bool>& toRemove);

  /**
   * @brief Remove soluble parts from the current state
   *
   * @param rescale whether to rescale the box and coordinates, keeping the
   * density constant
   */
  void removeSolubleFraction(bool rescale = true);

  /**
   * @brief Get the internal CrosslinkerUniverse representation without
   * sampling bead coordinates or constructing a Universe.
   *
   * @return const CrosslinkerUniverse&
   */
  const CrosslinkerUniverse& getCrosslinkerUniverse() const
  {
    return this->simplifiedUniverse;
  }

  /**
   * @brief Get the simulation box.
   *
   * @return const pylimer_tools::entities::Box&
   */
  const pylimer_tools::entities::Box& getBox() const { return this->box; }

  /**
   * @brief Sample entanglements directly on the internal CrosslinkerUniverse
   * without constructing a Universe.
   *
   * @param nrOfEntanglementsToSample
   * @param upperCutoff
   * @param lowerCutoff
   * @param minimumNrOfEntanglements
   * @param sameStrandCutoff
   * @param seed
   * @param filterDanglingAndSoluble
   * @return
   * pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
   */
  pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
  sampleEntanglements(size_t nrOfEntanglementsToSample,
                      double upperCutoff,
                      double lowerCutoff = 0.,
                      size_t minimumNrOfEntanglements = 0,
                      double sameStrandCutoff =
                        pylimer_tools::sim::mehp::DEFAULT_SAME_STRAND_CUTOFF,
                      const std::string& seed = "",
                      bool filterDanglingAndSoluble = true) const;

  pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
  sampleEntanglements(
    size_t nrOfEntanglementsToSample,
    double upperCutoff,
    double lowerCutoff,
    size_t minimumNrOfEntanglements,
    double sameStrandCutoff,
    const std::string& seed,
    pylimer_tools::topo::entanglement_detection::EntanglementFilteringMode
      filteringMode) const;

  /**
   * @brief Build a canonical @ref pylimer_tools::sim::mehp::MEHPNetwork from
   * the current simplified universe and optional sampled entanglements.
   *
   * @param entanglements Optional pre-sampled strand-pair entanglements
   * @param entanglementMode Entanglement representation mode
   * @param removeDanglingChains Omit dangling chains when true
   * @param includeFreeChains Include free chains also with
   * EntanglementMode::NONE
   * @return pylimer_tools::sim::mehp::MEHPNetwork
   */
  [[nodiscard]] pylimer_tools::sim::mehp::MEHPNetwork getMEHPNetwork(
    const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
      entanglements = {},
    pylimer_tools::sim::mehp::EntanglementMode entanglementMode =
      pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS,
    bool removeDanglingChains = false,
    bool includeFreeChains = false) const;

  /**
   * @brief Construct a unified @ref pylimer_tools::sim::mehp::MEHPSimulator
   * from the current simplified universe and optional pre-sampled
   * entanglements.
   *
   * @param entanglements Optional pre-sampled strand-pair entanglements
   * @param entanglementMode Entanglement representation mode
   * @param evaluator Optional constitutive force evaluator (defaults to
   *        HookeanForceEvaluator(1.0) when null)
   * @param is2D Treat system as 2D when true
   * @param crossLinkerType Atom type identifying crosslinkers
   * @param removeDanglingChains Omit dangling chains when true
   * @param includeFreeChains Include free chains also with
   * EntanglementMode::NONE
   * @return pylimer_tools::sim::mehp::MEHPSimulator
   */
  [[nodiscard]] pylimer_tools::sim::mehp::MEHPSimulator getMEHPSimulator(
    const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
      entanglements = {},
    pylimer_tools::sim::mehp::EntanglementMode entanglementMode =
      pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS,
    std::shared_ptr<pylimer_tools::sim::mehp::MEHPForceEvaluator> evaluator =
      nullptr,
    bool is2D = false,
    int crossLinkerType = 2,
    bool removeDanglingChains = false,
    bool includeFreeChains = false) const;

  /**
   * @brief Sample random entanglements from the simplified universe and
   * construct a unified @ref pylimer_tools::sim::mehp::MEHPSimulator.
   *
   * @param nrOfEntanglementsToSample Target number of entanglements to sample
   * @param upperCutoff Upper pair sampling cutoff
   * @param lowerCutoff Lower pair sampling cutoff
   * @param minimumNrOfEntanglements Minimum entanglements required if possible
   * @param sameStrandCutoff Minimum chemical distance for same-strand pairs
   * @param seed PRNG seed string (empty uses generator seed)
   * @param filteringMode Which entanglements on inactive strands to omit
   * @param entanglementMode Entanglement representation mode
   * @param evaluator Optional constitutive force evaluator (defaults to
   *        HookeanForceEvaluator(1.0) when null)
   * @param is2D Treat system as 2D when true
   * @param crossLinkerType Atom type identifying crosslinkers
   * @return pylimer_tools::sim::mehp::MEHPSimulator
   */
  [[nodiscard]] pylimer_tools::sim::mehp::MEHPSimulator getMEHPSimulator(
    size_t nrOfEntanglementsToSample,
    double upperCutoff,
    double lowerCutoff = 0.0,
    size_t minimumNrOfEntanglements = 0,
    double sameStrandCutoff =
      pylimer_tools::sim::mehp::DEFAULT_SAME_STRAND_CUTOFF,
    const std::string& seed = "",
    pylimer_tools::topo::entanglement_detection::EntanglementFilteringMode
      filteringMode = pylimer_tools::topo::entanglement_detection::
        EntanglementFilteringMode::OMIT_INACTIVE,
    pylimer_tools::sim::mehp::EntanglementMode entanglementMode =
      pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS,
    std::shared_ptr<pylimer_tools::sim::mehp::MEHPForceEvaluator> evaluator =
      nullptr,
    bool is2D = false,
    int crossLinkerType = 2) const;

  /**
   * @brief Run force relaxation to improve the statistics of the crosslinked
   * strands
   *
   * Only the crosslink positions are stored, not the periodic image each strand
   * is relaxed in: beads and simulators created afterwards connect the
   * crosslinks by the minimum image. Strands whose relaxed end-to-end vector
   * does not fit into half the box are therefore realised differently from how
   * they were relaxed.
   *
   * @param assumeBoxLargeEnough if true, the minimum image is also used during
   * the relaxation, which is consistent with the realisation afterwards but
   * lets strands spanning the box collapse
   */
  void relaxCrosslinks(bool assumeBoxLargeEnough = false);

  /**
   * @brief Count how many atoms are currently in the system
   *
   * @return size_t
   */
  size_t getCurrentNrOfAtoms() const;

  /**
   * @brief Count how many bonds are currently in the system
   *
   * @return size_t
   */
  size_t getCurrentNrOfBonds() const;

  double getCurrentCrosslinkerConversion() const;

  double getCurrentStrandsConversion() const;

  size_t getCurrentNrOfAvailableCrosslinkSites() const
  {
    return static_cast<size_t>(this->nrOfAvailableCrosslinkSites);
  }

  /**
   * @brief Check if the internal state of the universe is consistent
   *
   */
  void validateInternalState() const;

  /**
   * @brief Add star-like crosslinkers with pre-connected strands
   *
   * @param nrOfStars number of star crosslinkers to add
   * @param functionality functionality of each star crosslinker (number of
   * strands)
   * @param beadsPerStrand number of beads in each strand
   * @param crosslinkerAtomType atom type for the crosslinker
   * @param strandAtomType atom type for the strand beads
   * @param positionDistribution how to place the star centres
   */
  void addStarCrosslinkers(int nrOfStars,
                           int functionality,
                           int beadsPerStrand,
                           int crosslinkerAtomType = 2,
                           int strandAtomType = 1,
                           PositionDistribution positionDistribution =
                             PositionDistribution::WHITE_NOISE);

  /**
   * @brief Link two free strand ends together directly
   *
   * The partner is chosen with the weight exp(-3 r^2 / (2 (N + 1) <b^2> C)),
   * with r the distance between the crosslinks at the other ends of the two
   * strands and N their total number of beads, times the loop probabilities.
   * If one of the strands has no crosslink, the weight is 1. Pairs further
   * apart than the max distance are not considered.
   *
   * @param strandIdx index of the strand to link
   * @param candidateStrands list of candidate strands to link to
   * @param cInfinity statistical parameter for end-to-end distance calculation
   * @return the idx of the other chosen strand, or -1 if no suitable pair was
   * found
   */
  long int linkStrandToStrand(const size_t strandIdx,
                              const std::vector<size_t>& candidateStrands,
                              const double cInfinity = 1.);

  long int linkStrandToStrand(const size_t strandIdx,
                              const double cInfinity = 1.)
  {
    return this->linkStrandToStrand(
      strandIdx, this->findFreeStrandEnds(), cInfinity);
  };

  bool linkStrandToStrand(const double cInfinity = 1.)
  {
    validateCInfinity(cInfinity);
    std::vector<size_t> candidates = this->findFreeStrandEnds();
    this->warnIfBoxTooSmallForStrandPairs(candidates, cInfinity);

    // random order; an end without any partner in reach is skipped
    std::ranges::shuffle(candidates, this->rng);
    for (const size_t strandIdx : candidates) {
      if (this->linkStrandToStrandImpl(strandIdx, candidates, cInfinity) >= 0) {
        return true;
      }
    }

    return false;
  };

  /**
   * @brief Link free strand ends to each other until target conversion is
   * reached
   *
   * The conversion is the fraction of the connectable strand ends (all but the
   * EMPTY_BACKGROUND ones) at the time of this call that is not free anymore.
   * Partners are chosen as in linkStrandToStrand(); with a max distance, this
   * scales about linearly with the number of strands, without, quadratically.
   *
   * @param targetStrandConversion target conversion of free strand ends
   * @param cInfinity statistical parameter for end-to-end distance calculation
   */
  void linkStrandsToStrandsToConversion(double targetStrandConversion,
                                        double cInfinity = 1.);

  /**
   * @brief Find all free strand ends (not connected to any crosslinker)
   *
   * @return std::vector<size_t> vector of strand indices
   */
  std::vector<size_t> findFreeStrandEnds() const;

  /** Count the strand ends in a state such as UNCONNECTED */
  size_t countStrandEnds(long int state) const;

  /**
   * @brief General implementation for adding functionalized strands with
   * customizable crosslink selection
   *
   * This method allows for flexible crosslink placement by accepting a custom
   * selector function. The selector function is called for each bead position
   * and returns whether that bead should be converted to a crosslink and what
   * functionality it should have.
   *
   * @param nrOfStrands number of strands to add
   * @param beadsPerStrand vector specifying beads per strand
   * @param crosslinkSelector function that determines if a bead should be
   * converted to crosslink. Takes (strandIndex, beadIndex, totalBeads) and
   * returns (shouldConvert, functionality)
   * @param defaultCrosslinkFunctionality default functionality for crosslinks
   * (used for adding crosslinker atoms)
   * @param crosslinkerAtomType atom type for crosslinkers
   * @param strandAtomType atom type for strand beads
   * @param positionDistribution how to place the crosslinks
   */
  void addFunctionalizedStrandsImpl(
    int nrOfStrands,
    const std::vector<int>& beadsPerStrand,
    std::function<std::pair<bool, int>(int, int, int)> crosslinkSelector,
    int defaultCrosslinkFunctionality,
    int crosslinkerAtomType,
    int strandAtomType,
    PositionDistribution positionDistribution);

#ifdef CEREALIZABLE
  // This method lets cereal know which data members to serialize
  template<class Archive>
  void serialize(Archive& archive)
  {
    archive(beadDistance,
            meanSquaredBeadDistance,
            primaryLoopProbability,
            secondaryLoopProbability,
            maxDistanceProvider.raw(),
            nMcSteps,
            chainEquilibrationMode,
            rng,
            strandSeedRng,
            distX,
            distY,
            distZ,
            simplifiedUniverse,
            originalNrOfAvailableCrosslinkSites,
            nrOfAvailableCrosslinkSites,
            remainingCrossLinkerFunctionality,
            xlinkNeighbourList,
            box); // serialize things by passing them to the archive
  }
#endif

private:
  /// settings
  double beadDistance;
  double meanSquaredBeadDistance;
  double primaryLoopProbability = 1.0;
  double secondaryLoopProbability = 1.0;
  ClonePtr<MaxDistanceProvider> maxDistanceProvider;
  size_t nMcSteps = 0;
  pylimer_tools::sim::ChainEquilibrationMode chainEquilibrationMode =
    pylimer_tools::sim::ChainEquilibrationMode::METROPOLIS_MC;
  /// random distributions
  std::mt19937 rng;
  std::mt19937 strandSeedRng;
  std::uniform_real_distribution<double> distX;
  std::uniform_real_distribution<double> distY;
  std::uniform_real_distribution<double> distZ;

  /// state
  CrosslinkerUniverse simplifiedUniverse;
  long int originalNrOfAvailableCrosslinkSites = 0;
  long int nrOfAvailableCrosslinkSites = 0;
  std::vector<int> remainingCrossLinkerFunctionality;
  pylimer_tools::entities::EigenNeighbourList xlinkNeighbourList;
  // Free crosslink sites per neighbour list bucket, for partner sampling.
  // Empty if outdated, i.e., after any change of the crosslinks other than
  // changeFreeSites().
  std::vector<long int> freeSitesPerBucket;
  // Strand size of the last warning on the box size, not serialized
  double largestRmsWarnedAbout = 0.;
  std::vector<std::pair<size_t, double>> nearbyBuckets;
  std::vector<double> cumulativeBucketWeights;
  pylimer_tools::entities::Box box;

  /**
   * @brief Fast topological lower-bound estimate of the soluble weight fraction
   *        for an entanglement-free phantom network under tracked PBC offsets.
   *
   * Marks every connected component of crosslinks containing a cycle with
   * non-zero periodic winding as active and counts atoms in those components
   * (crosslinks plus beads of incident strands). Mathematically guarantees
   * `w_sol_MEHP >= estimateSolubleWeightFraction()`.
   */
  [[nodiscard]] double estimateSolubleWeightFraction() const;

  /**
   * @brief Get the Current random seed for reproducibility
   *
   * @return std::string
   */
  std::string getCurrentSeed() const
  {
    std::ostringstream oss;
    oss << this->rng;
    return oss.str();
  }

  /**
   * @brief Tell a strand how it is connected to a crosslink.
   * Automatically decides whether it is `from` or `to`
   *
   * @param strandIdx
   * @param crosslinkIdx
   * @param ignoreInexistent whether to throw an error if the crosslink does
   * not exist yet, or not
   */
  void linkStrandToCrosslink(size_t strandIdx,
                             size_t crosslinkIdx,
                             bool ignoreInexistent = false);

  /**
   * @brief Add atoms (incl. type, id etc.) with given positions to the
   * universe
   *
   * @param nrOfAtomsToAdd the nr. of atoms to add to the universe
   * @param atomType the type of the atoms to add
   * @return std::vector<size_t> the ids of the inserted atoms
   */
  std::vector<size_t> addXlinkAtoms(int nrOfAtomsToAdd,
                                    int atomType,
                                    const Eigen::VectorXd& coordinates);

  /**
   * @brief Generate positions randomly
   *
   * @param nSamples the number of positions to generate
   * @return Positions
   */
  Eigen::VectorXd generateRandomPositions(
    const int nSamples,
    const PositionDistribution positionDistribution =
      PositionDistribution::WHITE_NOISE)
  {
    if (positionDistribution == PositionDistribution::WHITE_NOISE) {
      return this->generateRandomWhitePositions(nSamples);
    } else {
      return this->generateRandomBluePositions(nSamples);
    }
  }

  /**
   * @brief Generate positions randomly (can lead to clustering)
   *
   * @param nSamples the number of positions to generate
   * @return Positions
   */
  Eigen::VectorXd generateRandomWhitePositions(int nSamples);

  /**
   * @brief Generate positions randomly according to blue noise type sampling
   *
   * @param nSamples the number of positions to generate
   * @return Positions
   */
  Eigen::VectorXd generateRandomBluePositions(int nSamples);

  /**
   * @brief find an Atom in a collection with an objective distance
   *
   * @param from the Atom to start the distance from
   * @param desiredR02 the distance to target if possible
   * @param maxDistance the maximum distance to accept random matches from
   * @return long int the index in possiblePartners that matches best,
   * negative if none found
   */
  long int findAppropriateLink(size_t from,
                               const double desiredR02,
                               const double maxDistance);

  /**
   * @brief Sample a partner like findAppropriateLink() does, but without
   * evaluating every crosslink within maxDistance: choose a neighbour list
   * bucket, then a free site in it, and accept it with its weight relative to
   * the bound used to choose the bucket.
   *
   * @return long int the partner, negative if none was accepted
   */
  long int samplePartnerFromBuckets(size_t from,
                                    double normalisationFactorInExponential,
                                    double maxDistance);

  [[nodiscard]] Eigen::Vector3d getCrosslinkPosition(size_t crosslinkIdx) const;

  /**
   * @brief Sum the free sites of the crosslinks in each neighbour list bucket
   */
  [[nodiscard]] std::vector<long int> computeFreeSitesPerBucket() const;

  /**
   * @brief Change the nr of free sites of one crosslink, and the totals
   */
  void changeFreeSites(size_t crosslinkIdx, int delta);

  /**
   * @brief The weight of linking a strand starting at `from` to the crosslink
   * `to`: its free sites times the Gaussian and loop weights, not positive if
   * not possible
   */
  [[nodiscard]] double evaluatePartnerProbability(
    size_t from,
    size_t to,
    double normalisationFactorInExponential,
    double maxDistance) const;

  [[nodiscard]] double evaluatePartnerLogWeight(
    size_t from,
    size_t to,
    double normalisationFactorInExponential,
    double maxDistance) const;

  /** The log weight of a link, not considering the free sites */
  [[nodiscard]] double computeLinkLogWeight(
    size_t from,
    size_t to,
    double normalisationFactorInExponential,
    double maxDistance) const;

  void warnIfBoxTooSmallForMaxRms(double maxRms);

  void warnIfBoxTooSmallForStrands(const std::vector<size_t>& strandIndices,
                                   double cInfinity);

  void warnIfBoxTooSmallForStrandPairs(
    const std::vector<size_t>& strandIndices,
    double cInfinity,
    std::optional<size_t> fixedStrandIdx = std::nullopt);

  long int linkStrandToStrandImpl(size_t strandIdx,
                                  const std::vector<size_t>& candidateStrands,
                                  double cInfinity);

  /**
   * @brief The product of the loop probabilities that apply to a link between
   * the crosslinks `from` and `to`
   */
  [[nodiscard]] double computeLoopFactor(size_t from, size_t to) const;

  /**
   * @brief The crosslink at the other end of a strand with a free end, or
   * UNCONNECTED / EMPTY_BACKGROUND if there is none
   */
  [[nodiscard]] long int getAnchorOfFreeStrand(size_t strandIdx) const;

  double getIdealCutoff(double cInfinity = 1.) const;

  /**
   * @brief Re-initialize the neighbour list of the crosslinks
   *
   */
  void resetNeighbourList(double cInfinity = 1.0);

  /**
   * @brief Update the coordinates stored in the neighbour list
   *
   */
  void updateNeighbourListCoordinates();

  /**
   * @brief Re-initialize the neighbour list only if it does not suit the
   * current box and cutoff. The methods that add or move crosslinks keep its
   * coordinates up to date.
   */
  void ensureNeighbourList(double cInfinity);

  ///// Utility functions
  /**
   * @brief compute the distance between two crosslinks, given by their
   * indices
   *
   * @param i
   * @param j
   * @return double
   */
  double distanceBetween(size_t i, size_t j) const;

  Eigen::Vector3d getVectorBetween(size_t i, size_t j) const;

  /**
   * @brief The id for the next crosslink chain: ids never decrease with the
   * crosslink index
   */
  [[nodiscard]] int getNextXlinkChainId() const
  {
    return this->simplifiedUniverse.xlinkChainId.empty()
             ? 0
             : this->simplifiedUniverse.xlinkChainId.back() + 1;
  }

  double getDistance(double x1,
                     double y1,
                     double z1,
                     double x2,
                     double y2,
                     double z2) const;

  Eigen::Vector3d sampleCoordinatesWithinNBeadDistance(int nBeads);

  /**
   * @brief Copy the crosslinker coordinates into an Eigen::VectorXd
   *
   * @return Eigen::VectorXd
   */
  Eigen::VectorXd getCrosslinkCoordinates() const;

  /**
   * @brief Join a free end of each of two strands. The merged strand gets the
   * index keptIdx; droppedIdx is left without connections, to be removed by the
   * caller.
   */
  void mergeStrands(size_t keptIdx, size_t droppedIdx);

  /**
   * @brief The logarithm of the weight of linking the free ends of two strands,
   * -infinity if they cannot be linked
   */
  [[nodiscard]] double computeStrandPairLogWeight(size_t strandIdx1,
                                                  size_t strandIdx2,
                                                  double cInfinity) const;
};
} // namespace pylimer_tools::utils
