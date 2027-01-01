#include "MCUniverseGenerator.h"

#include "BoolUtils.h"
#include "ParallelExceptionGuard.h"
#include "PeriodicGridUtils.h"
#include <limits>
#include <numbers>
#include <numeric>

namespace pylimer_tools::utils {
namespace {
  std::vector<size_t> indicesOfSetFlagsDescending(
    const std::vector<bool>& flags)
  {
    std::vector<size_t> indices;
    for (size_t i = flags.size(); i > 0; --i) {
      if (flags[i - 1]) {
        indices.push_back(i - 1);
      }
    }
    return indices;
  }

  /** Sample an index with probability proportional to exp(logWeight) */
  size_t sampleFromLogWeights(std::vector<double>& logWeights,
                              std::mt19937& rng)
  {
    // relative to the largest one, since all of them might underflow
    const double maxLogWeight = *std::ranges::max_element(logWeights);
    for (double& weight : logWeights) {
      weight = std::exp(weight - maxLogWeight);
    }
    std::discrete_distribution<size_t> distribution(logWeights.begin(),
                                                    logWeights.end());
    return distribution(rng);
  }

  void requireMinLength(const std::vector<int>& lengths,
                        const int minLength,
                        const std::string& message)
  {
    INVALIDARG_EXP_IFN(
      std::ranges::all_of(
        lengths, [minLength](const int length) { return length >= minLength; }),
      message);
  }
} // namespace

void
MCUniverseGenerator::setBeadDistance(const double newBeadDistance,
                                     const bool updateMeanSquared)
{
  INVALIDARG_EXP_IFN(newBeadDistance > 0, "Invalid mean bead distance");
  INVALIDARG_EXP_IFN(std::isfinite(newBeadDistance),
                     "Invalid mean bead distance");
  this->beadDistance = newBeadDistance;
  if (updateMeanSquared) {
    this->meanSquaredBeadDistance =
      (3. / 8.) * std::numbers::pi *
      pylimer_tools::utils::square(this->beadDistance);
    RUNTIME_EXP_IFN(this->meanSquaredBeadDistance > 0,
                    "Invalid mean squared bead distance");
  }
}

void
MCUniverseGenerator::setMeanSquaredBeadDistance(
  const double newMeanSquaredBeadDistance,
  const bool updateMean)
{
  INVALIDARG_EXP_IFN(newMeanSquaredBeadDistance > 0,
                     "Invalid mean squared bead distance");
  INVALIDARG_EXP_IFN(std::isfinite(newMeanSquaredBeadDistance),
                     "Invalid mean squared bead distance");
  this->meanSquaredBeadDistance = newMeanSquaredBeadDistance;
  if (updateMean) {
    this->beadDistance =
      std::sqrt(this->meanSquaredBeadDistance / ((3. / 8.) * std::numbers::pi));
    RUNTIME_EXP_IFN(this->beadDistance > 0, "Invalid mean bead distance");
  }
}

void
MCUniverseGenerator::configPrimaryLoopProbability(
  const double newPrimaryLoopProbability)
{
  INVALIDARG_EXP_IFN(newPrimaryLoopProbability >= 0,
                     "Invalid primary loop formation probability");
  this->primaryLoopProbability = newPrimaryLoopProbability;
}

void
MCUniverseGenerator::configSecondaryLoopProbability(
  const double newSecondaryLoopProbability)
{
  INVALIDARG_EXP_IFN(newSecondaryLoopProbability >= 0,
                     "Invalid secondary loop formation probability");
  this->secondaryLoopProbability = newSecondaryLoopProbability;
}

void
MCUniverseGenerator::disableMaxDistance()
{
  this->configMaxDistanceProvider(std::make_unique<NoMaxDistanceProvider>());
}

void
MCUniverseGenerator::useLinearMaxDistance(double newMultiplier)
{
  this->configMaxDistanceProvider(
    std::make_unique<LinearMaxDistanceProvider>(newMultiplier));
}

void
MCUniverseGenerator::useZScoreMaxDistance(
  const double newStdMultiplier,
  const std::optional<double> innerMultiplier)
{
  this->configMaxDistanceProvider(std::make_unique<ZScoreMaxDistanceProvider>(
    newStdMultiplier, innerMultiplier.value_or(this->meanSquaredBeadDistance)));
}

void
MCUniverseGenerator::configMaxDistanceProvider(
  std::unique_ptr<MaxDistanceProvider> newMaxDistanceProvider)
{
  INVALIDARG_EXP_IFN(newMaxDistanceProvider != nullptr,
                     "The maximum distance provider must not be null.");
  this->maxDistanceProvider.reset(std::move(newMaxDistanceProvider));
  this->resetNeighbourList();
}

entities::Universe
MCUniverseGenerator::getUniverse() const
{
#ifndef NDEBUG
  this->validateInternalState();
#endif

  entities::Universe universe = entities::Universe(this->box);
  const size_t nCrosslinks = this->simplifiedUniverse.xlinkTypes.size();
  const size_t nrOfAtoms = this->getCurrentNrOfAtoms();
  std::vector<double> xs;
  xs.reserve(nrOfAtoms);
  std::vector<double> ys;
  ys.reserve(nrOfAtoms);
  std::vector<double> zs;
  zs.reserve(nrOfAtoms);
  std::vector<int> types;
  types.reserve(nrOfAtoms);

  std::vector<pylimer_tools::entities::AtomId> bondsFrom;
  std::vector<pylimer_tools::entities::AtomId> bondsTo;
  const size_t nrOfBonds = this->getCurrentNrOfBonds();
  bondsFrom.reserve(nrOfBonds);
  bondsTo.reserve(nrOfBonds);

  // Add the crosslinkers
  pylimer_tools::entities::AtomId currentId = 1;
  for (size_t i = 0; i < nCrosslinks; ++i) {
    xs.push_back(this->simplifiedUniverse.xlinkX[i]);
    ys.push_back(this->simplifiedUniverse.xlinkY[i]);
    zs.push_back(this->simplifiedUniverse.xlinkZ[i]);
    types.push_back(this->simplifiedUniverse.xlinkTypes[i]);
    currentId += 1;
  }

  // Sample the strands using their deterministic per-strand seeds
  assert(this->simplifiedUniverse.strandFrom.size() ==
         this->simplifiedUniverse.strandTo.size());
  assert(this->simplifiedUniverse.strandSeeds.size() ==
         this->simplifiedUniverse.strandFrom.size());
  const size_t nStrands = this->simplifiedUniverse.strandFrom.size();
  // first bead index (into the xs/ys/zs arrays) of every strand
  std::vector<size_t> strandBeadOffset(nStrands + 1, 0);
  strandBeadOffset[0] = nCrosslinks;
  for (size_t strandI = 0; strandI < nStrands; ++strandI) {
    const long int strandEnd1 = this->simplifiedUniverse.strandFrom[strandI];
    const long int strandEnd2 = this->simplifiedUniverse.strandTo[strandI];
    const int nBeadsInStrand = this->simplifiedUniverse.beadsInStrand[strandI];
    if (strandEnd1 < 0) {
      RUNTIME_EXP_IFN(
        strandEnd2 < 0,
        "if first end is not associated, expected second to be as well");
      RUNTIME_EXP_IFN(nBeadsInStrand >= 1,
                      "Cannot generate free chain with 0 beads");
    } else if (strandEnd2 < 0) {
      RUNTIME_EXP_IFN(nBeadsInStrand >= 1,
                      "Cannot generate dangling chain with 0 beads");
      bondsFrom.push_back(
        static_cast<pylimer_tools::entities::AtomId>(strandEnd1) + 1);
      bondsTo.push_back(currentId);
    } else {
      RUNTIME_EXP_IFN(strandEnd1 != -1 && strandEnd2 != -1,
                      "Expected both ends to have an associated crosslinker");

      if (nBeadsInStrand > 0) {
        bondsFrom.push_back(
          static_cast<pylimer_tools::entities::AtomId>(strandEnd1) + 1);
        bondsTo.push_back(currentId);
        bondsFrom.push_back(
          static_cast<pylimer_tools::entities::AtomId>(strandEnd2) + 1);
        bondsTo.push_back(
          currentId +
          static_cast<pylimer_tools::entities::AtomId>(nBeadsInStrand) - 1);
      } else {
        RUNTIME_EXP_IFN(nBeadsInStrand == 0,
                        "Cannot generate chain with " +
                          std::to_string(nBeadsInStrand) + " beads.");
        bondsFrom.push_back(
          static_cast<pylimer_tools::entities::AtomId>(strandEnd1) + 1);
        bondsTo.push_back(
          static_cast<pylimer_tools::entities::AtomId>(strandEnd2) + 1);
      }
    }

    // register the new beads and bonds between them
    if (nBeadsInStrand > 0) {
      for (int i = 1; i < nBeadsInStrand; ++i) {
        bondsFrom.push_back(currentId + i - 1);
        bondsTo.push_back(currentId + i);
      }
      currentId += static_cast<pylimer_tools::entities::AtomId>(nBeadsInStrand);
      strandBeadOffset[strandI + 1] =
        strandBeadOffset[strandI] + static_cast<size_t>(nBeadsInStrand);
    } else {
      strandBeadOffset[strandI + 1] = strandBeadOffset[strandI];
    }
  }

  // The strands are independent (per-strand seeds): sample them in parallel
  // directly into their final slots. The result is thus independent of the
  // number of threads.
  const size_t nTotalAtoms = strandBeadOffset[nStrands];
  std::vector<pylimer_tools::entities::AtomId> ids(nTotalAtoms);
  std::iota(ids.begin(), ids.end(), pylimer_tools::entities::AtomId{ 1 });
  types.resize(nTotalAtoms);
  xs.resize(nTotalAtoms);
  ys.resize(nTotalAtoms);
  zs.resize(nTotalAtoms);

  pylimer_tools::utils::ParallelExceptionGuard exceptionGuard;
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(dynamic, 64) if (nTotalAtoms >= 20000)
#endif
  for (size_t strandI = 0; strandI < nStrands; ++strandI) {
    exceptionGuard.run([&]() {
      const int nBeadsInStrand =
        this->simplifiedUniverse.beadsInStrand[strandI];
      if (nBeadsInStrand <= 0) {
        return;
      }
      const Eigen::VectorXd coordinates =
        pylimer_tools::topo::entanglement_detection::sampleStrandBeadsOnDemand(
          this->box,
          this->simplifiedUniverse,
          strandI,
          this->simplifiedUniverse.strandSeeds[strandI],
          static_cast<int>(this->nMcSteps),
          this->chainEquilibrationMode);
      RUNTIME_EXP_IFN(coordinates.size() == 3 * nBeadsInStrand,
                      "Inconsistent coordinate size");
      RUNTIME_EXP_IFN(!coordinates.array().isNaN().any(),
                      "Coordinates contain NaN in strand " +
                        std::to_string(strandI + 1));
      const size_t offset = strandBeadOffset[strandI];
      const int beadType = this->simplifiedUniverse.strandBeadType[strandI];
      for (int i = 0; i < nBeadsInStrand; ++i) {
        const size_t idx = offset + static_cast<size_t>(i);
        types[idx] = beadType;
        xs[idx] = coordinates(3 * i);
        ys[idx] = coordinates(3 * i + 1);
        zs[idx] = coordinates(3 * i + 2);
      }
    });
  }
  exceptionGuard.rethrowIfException();

  assert(xs.size() == ys.size() && xs.size() == zs.size() &&
         xs.size() == ids.size() && types.size() == nrOfAtoms);

  std::vector<int> nx(nTotalAtoms);
  std::vector<int> ny(nTotalAtoms);
  std::vector<int> nz(nTotalAtoms);
  for (size_t i = 0; i < nTotalAtoms; ++i) {
    this->box.wrapCoordinatesWithImageFlags(
      xs[i], ys[i], zs[i], xs[i], ys[i], zs[i], nx[i], ny[i], nz[i]);
  }

  universe.addAtoms(ids, types, xs, ys, zs, nx, ny, nz);
  universe.addBonds(bondsFrom, bondsTo);
  return universe;
}

void
MCUniverseGenerator::addCrosslinkersAt(const Eigen::VectorXd& coordinates,
                                       const int crosslinkerFunctionality,
                                       const int crossLinkerAtomType)
{
  INVALIDARG_EXP_IFN(coordinates.size() % 3 == 0,
                     "Length of coordinates must be a multiple of 3");
  INVALIDARG_EXP_IFN(crosslinkerFunctionality >= 0,
                     "Expecting positive crosslinker functionality, got " +
                       std::to_string(crosslinkerFunctionality) + ".");
  const size_t nCrosslinkerBefore =
    this->remainingCrossLinkerFunctionality.size();

  const size_t nrOfCrosslinkers = static_cast<size_t>(coordinates.size() / 3);
  const size_t functionality = static_cast<size_t>(crosslinkerFunctionality);

  this->addXlinkAtoms(
    static_cast<int>(nrOfCrosslinkers), crossLinkerAtomType, coordinates);

  this->remainingCrossLinkerFunctionality.reserve(nCrosslinkerBefore +
                                                  nrOfCrosslinkers);
  this->originalNrOfAvailableCrosslinkSites += functionality * nrOfCrosslinkers;
  this->nrOfAvailableCrosslinkSites += functionality * nrOfCrosslinkers;
  for (size_t i = 0; i < nrOfCrosslinkers; ++i) {
    this->remainingCrossLinkerFunctionality.push_back(crosslinkerFunctionality);
  }
  this->updateNeighbourListCoordinates();
#ifndef NDEBUG
  this->validateInternalState();
#endif
}

void
MCUniverseGenerator::addCrosslinkers(
  const int nrOfCrosslinkers,
  const int crosslinkerFunctionality,
  const int crossLinkerAtomType,
  const PositionDistribution positionDistribution)
{
  INVALIDARG_EXP_IFN(nrOfCrosslinkers >= 0,
                     "Number of crosslinkers must be non-negative.");
  const Eigen::VectorXd randomPos =
    this->generateRandomPositions(nrOfCrosslinkers, positionDistribution);

  this->addCrosslinkersAt(
    randomPos, crosslinkerFunctionality, crossLinkerAtomType);
}

void
MCUniverseGenerator::addRandomlyFunctionalizedStrands(
  const int nrOfStrands,
  const std::vector<int>& beadsPerStrand,
  double functionalizationProbability,
  const int crosslinkerFunctionality,
  const int crosslinkerAtomType,
  const int strandAtomType,
  const PositionDistribution positionDistribution)
{
  INVALIDARG_EXP_IFN(nrOfStrands > 0, "Cannot add 0 or less strands");
  INVALIDARG_EXP_IFN(
    functionalizationProbability >= 0.,
    "Functionalization probability must be larger or equal to 0.");
  INVALIDARG_EXP_IFN(crosslinkerFunctionality >= 1,
                     "Crosslinker functionality must be at least 1. Use "
                     "normal chains instead for lower functionalities.");
  INVALIDARG_EXP_IFN(
    crosslinkerFunctionality == 1 || functionalizationProbability <= 1.,
    "Functionalization probability must be smaller than 1, or the "
    "crosslinker functionality must be 1.");
  INVALIDARG_EXP_IFN(static_cast<size_t>(nrOfStrands) == beadsPerStrand.size(),
                     "Inconsistent sizes");

  // Create a random crosslink selector lambda
  std::uniform_real_distribution<double> randomDist(0., 1.);
  int nRepeat = 1;
  if (functionalizationProbability > 1.) {
    nRepeat = static_cast<int>(std::ceil(functionalizationProbability));
    functionalizationProbability /= static_cast<double>(nRepeat);
  }

  auto crosslinkSelector = [&](int strandIndex,
                               int beadIndex,
                               int totalBeads) -> std::pair<bool, int> {
    bool convertThisBead = false;
    int functionality = 0;
    for (int j = 0; j < nRepeat; ++j) {
      if (randomDist(this->rng) < functionalizationProbability) {
        convertThisBead = true;
        functionality += crosslinkerFunctionality;
      }
    }
    return { convertThisBead, functionality };
  };

  this->addFunctionalizedStrandsImpl(nrOfStrands,
                                     beadsPerStrand,
                                     crosslinkSelector,
                                     crosslinkerFunctionality,
                                     crosslinkerAtomType,
                                     strandAtomType,
                                     positionDistribution);
}

void
MCUniverseGenerator::addFunctionalizedStrandsImpl(
  const int nrOfStrands,
  const std::vector<int>& beadsPerStrand,
  std::function<std::pair<bool, int>(int, int, int)> crosslinkSelector,
  const int defaultCrosslinkFunctionality,
  const int crosslinkerAtomType,
  const int strandAtomType,
  const PositionDistribution positionDistribution)
{
  INVALIDARG_EXP_IFN(nrOfStrands > 0, "Cannot add 0 or less strands");
  INVALIDARG_EXP_IFN(static_cast<size_t>(nrOfStrands) == beadsPerStrand.size(),
                     "Inconsistent sizes");
  INVALIDARG_EXP_IFN(defaultCrosslinkFunctionality >= 1,
                     "Crosslinker functionality must be at least 1. Use "
                     "normal chains instead for lower functionalities.");
  requireMinLength(
    beadsPerStrand, 1, "Functionalized strand length must be at least 1.");
#ifndef NDEBUG
  this->validateInternalState();
#endif

  const size_t nCrosslinksBefore =
    this->remainingCrossLinkerFunctionality.size();
  const size_t nStrandsBefore = this->simplifiedUniverse.strandFrom.size();
  const int firstChainId = this->getNextXlinkChainId();

  size_t nCrosslinks = 0;
  size_t nEffectiveStrands = 0;

  std::vector<int> strandIdOfCrosslink;
  std::vector<int> newCrosslinkFunctionality;

  for (size_t strandI = 0; strandI < static_cast<size_t>(nrOfStrands);
       ++strandI) {
    int lastSampledBead = -1;
    for (int i = 0; i < beadsPerStrand[strandI]; ++i) {
      auto [convertThisBead, functionality] = crosslinkSelector(
        static_cast<int>(strandI), i, beadsPerStrand[strandI]);

      if (convertThisBead) {
        // yes, we want to replace this bead `i` with a crosslink
        const size_t currentSpringIdx = nStrandsBefore + nEffectiveStrands;
        const int lengthToPrevious =
          i - (lastSampledBead >= 0 ? (lastSampledBead + 1) : 0);
        if (i > 0) {
          this->addStrand(lengthToPrevious,
                          strandAtomType,
                          UNCONNECTED,
                          lastSampledBead < 0 ? EMPTY_BACKGROUND : UNCONNECTED);
          nEffectiveStrands += 1;
        }

        // order matters here for the displacements afterwards
        if (lastSampledBead >= 0) {
          this->linkStrandToCrosslink(
            currentSpringIdx, nCrosslinksBefore + nCrosslinks - 1, true);
        }

        if (i > 0) {
          this->linkStrandToCrosslink(
            currentSpringIdx, nCrosslinksBefore + nCrosslinks, true);
        }

        strandIdOfCrosslink.push_back(firstChainId + static_cast<int>(strandI));
        newCrosslinkFunctionality.push_back(functionality);
        nCrosslinks += 1;
        lastSampledBead = i;
      }
    }

    if (lastSampledBead < beadsPerStrand[strandI] - 1) {
      // add dangling spring
      // possibly, this is the full spring if no crosslink was sampled
      const size_t currentSpringIdx = nStrandsBefore + nEffectiveStrands;
      assert(this->simplifiedUniverse.strandTo.size() == currentSpringIdx);

      const int remainingLength =
        beadsPerStrand[strandI] -
        (lastSampledBead >= 0 ? (lastSampledBead + 1) : 0);
      this->addStrand(remainingLength,
                      strandAtomType,
                      lastSampledBead < 0 ? EMPTY_BACKGROUND : UNCONNECTED,
                      EMPTY_BACKGROUND);
      if (lastSampledBead >= 0) {
        this->linkStrandToCrosslink(
          currentSpringIdx, nCrosslinksBefore + nCrosslinks - 1, true);
      }

      nEffectiveStrands += 1;
    }
  }

  // then, add the crosslink atoms
  // distances need to be taken into account, are handled later
  RUNTIME_EXP_IFN(nCrosslinks == strandIdOfCrosslink.size(),
                  "Did not register the expected number of crosslinks.");
  RUNTIME_EXP_IFN(nCrosslinks == newCrosslinkFunctionality.size(),
                  "Did not register the expected number of crosslinks.");
  this->addCrosslinkers(static_cast<int>(nCrosslinks),
                        defaultCrosslinkFunctionality,
                        crosslinkerAtomType,
                        positionDistribution);
  for (size_t newXlinkOffset = 0; newXlinkOffset < nCrosslinks;
       ++newXlinkOffset) {
    this->simplifiedUniverse.xlinkChainId[nCrosslinksBefore + newXlinkOffset] =
      strandIdOfCrosslink[newXlinkOffset];
    const int functionalityDifferenceToDesired =
      newCrosslinkFunctionality[newXlinkOffset] -
      this
        ->remainingCrossLinkerFunctionality[nCrosslinksBefore + newXlinkOffset];
    this->originalNrOfAvailableCrosslinkSites +=
      functionalityDifferenceToDesired;
    this->nrOfAvailableCrosslinkSites += functionalityDifferenceToDesired;
    this
      ->remainingCrossLinkerFunctionality[nCrosslinksBefore + newXlinkOffset] +=
      functionalityDifferenceToDesired;
  }

  // actually link the crosslinks to the crosslink strand
  for (size_t newStrandIdx = nStrandsBefore;
       newStrandIdx < nStrandsBefore + nEffectiveStrands;
       ++newStrandIdx) {
    const long int from = this->simplifiedUniverse.strandFrom[newStrandIdx];
    const long int to = this->simplifiedUniverse.strandTo[newStrandIdx];
    assert(from < static_cast<long int>(nCrosslinksBefore + nCrosslinks));
    assert(to < static_cast<long int>(nCrosslinksBefore + nCrosslinks));
    // do the linking that was omitted earlier
    if (from >= 0) {
      this->simplifiedUniverse.strandsOfXlink[static_cast<size_t>(from)]
        .push_back(static_cast<long int>(newStrandIdx));
    }
    if (to >= 0) {
      this->simplifiedUniverse.strandsOfXlink[static_cast<size_t>(to)]
        .push_back(static_cast<long int>(newStrandIdx));
    }

    if (from >= 0 && to >= 0) {
      const size_t fromIdx = static_cast<size_t>(from);
      const size_t toIdx = static_cast<size_t>(to);
      // finally, make sure that the coordinates of two subsequent
      // crosslinks match the required length of the respective strand
      Eigen::VectorXd delta = this->sampleCoordinatesWithinNBeadDistance(
        this->simplifiedUniverse.beadsInStrand[newStrandIdx]);

      this->simplifiedUniverse.xlinkX[toIdx] =
        this->simplifiedUniverse.xlinkX[fromIdx] + delta[0];
      this->simplifiedUniverse.xlinkY[toIdx] =
        this->simplifiedUniverse.xlinkY[fromIdx] + delta[1];
      this->simplifiedUniverse.xlinkZ[toIdx] =
        this->simplifiedUniverse.xlinkZ[fromIdx] + delta[2];

      // validate the distances
#ifndef NDEBUG
      const double distance = this->distanceBetween(fromIdx, toIdx);
      const double maxDistance =
        (this->simplifiedUniverse.beadsInStrand[newStrandIdx] + 2) *
        this->beadDistance;
      if (maxDistance > 1.) {
        RUNTIME_EXP_IFN(
          distance < maxDistance * 2.,
          "Distance adjustment does not seem to be correct: got " +
            std::to_string(distance) + " for chain with " +
            std::to_string(
              this->simplifiedUniverse.beadsInStrand[newStrandIdx]) +
            " beads and " + std::to_string(this->beadDistance) + " distance.");
      }
#endif
    }
  }

  this->updateNeighbourListCoordinates();
  this->validateInternalState();
}

void
MCUniverseGenerator::addRegularlySpacedFunctionalizedStrands(
  const int nrOfStrands,
  const std::vector<int>& beadsPerStrand,
  const int spacingBetweenCrosslinks,
  const int offsetToFirstCrosslink,
  const int crosslinkerFunctionality,
  const int crosslinkerAtomType,
  const int strandAtomType,
  const PositionDistribution positionDistribution)
{
  INVALIDARG_EXP_IFN(nrOfStrands > 0, "Cannot add 0 or less strands");
  INVALIDARG_EXP_IFN(spacingBetweenCrosslinks > 0,
                     "Spacing between crosslinks must be positive");
  INVALIDARG_EXP_IFN(offsetToFirstCrosslink >= 0,
                     "Offset to first crosslink must be non-negative");
  INVALIDARG_EXP_IFN(crosslinkerFunctionality >= 1,
                     "Crosslinker functionality must be at least 1. Use "
                     "normal chains instead for lower functionalities.");
  INVALIDARG_EXP_IFN(static_cast<size_t>(nrOfStrands) == beadsPerStrand.size(),
                     "Inconsistent sizes");

  // Create a regular spacing crosslink selector lambda
  auto crosslinkSelector = [&](int strandIndex,
                               int beadIndex,
                               int totalBeads) -> std::pair<bool, int> {
    bool convertThisBead = false;
    // Check if this bead position should be a crosslink
    if (beadIndex >= offsetToFirstCrosslink &&
        (beadIndex - offsetToFirstCrosslink) % spacingBetweenCrosslinks == 0) {
      convertThisBead = true;
    }
    return { convertThisBead, crosslinkerFunctionality };
  };

  this->addFunctionalizedStrandsImpl(nrOfStrands,
                                     beadsPerStrand,
                                     crosslinkSelector,
                                     crosslinkerFunctionality,
                                     crosslinkerAtomType,
                                     strandAtomType,
                                     positionDistribution);
}

void
MCUniverseGenerator::addCrosslinkStrands(
  const int nrOfCrosslinkStrands,
  const std::vector<int>& beadsPerStrand,
  const int crosslinkerFunctionality,
  const int crosslinkerAtomType,
  const int strandAtomType,
  const PositionDistribution positionDistribution)
{
  INVALIDARG_EXP_IFN(nrOfCrosslinkStrands > 0,
                     "Number of crosslink strands must be positive.");
  INVALIDARG_EXP_IFN(crosslinkerFunctionality >= 2,
                     "Crosslinker functionality must be at least 2. Use "
                     "solvent chains instead for lower functionalities.");
  INVALIDARG_EXP_IFN(static_cast<size_t>(nrOfCrosslinkStrands) ==
                       beadsPerStrand.size(),
                     "Inconsistent sizes");
  requireMinLength(beadsPerStrand, 0, "Beads per strand must be non-negative.");
#ifndef NDEBUG
  this->validateInternalState();
#endif
  const size_t nCrosslinksBefore =
    this->remainingCrossLinkerFunctionality.size();
  const size_t nStrandsBefore = this->simplifiedUniverse.strandFrom.size();

  // start with adding the ends
  this->addCrosslinkers(2 * nrOfCrosslinkStrands,
                        crosslinkerFunctionality,
                        crosslinkerAtomType,
                        positionDistribution);

  // then, add the middle strands
  this->addStrands(nrOfCrosslinkStrands, beadsPerStrand, strandAtomType);

  // finally, do the linking and adjustment of the positions
  for (size_t i = 0; i < static_cast<size_t>(nrOfCrosslinkStrands); ++i) {
    const size_t strandIdx = nStrandsBefore + i;
    const size_t from = nCrosslinksBefore + i * 2;
    const size_t to = nCrosslinksBefore + i * 2 + 1;
    // actually link these strands
    this->linkStrandToCrosslink(strandIdx, from, false);
    this->linkStrandToCrosslink(strandIdx, to, false);
    // make sure the positions make sense
    Eigen::VectorXd delta =
      this->sampleCoordinatesWithinNBeadDistance(beadsPerStrand[i]);

    this->simplifiedUniverse.xlinkX[to] =
      this->simplifiedUniverse.xlinkX[from] + delta[0];
    this->simplifiedUniverse.xlinkY[to] =
      this->simplifiedUniverse.xlinkY[from] + delta[1];
    this->simplifiedUniverse.xlinkZ[to] =
      this->simplifiedUniverse.xlinkZ[from] + delta[2];
    this->simplifiedUniverse.xlinkChainId[to] =
      this->simplifiedUniverse.xlinkChainId[from];
  }

  this->updateNeighbourListCoordinates();
  this->validateInternalState();
}

void
MCUniverseGenerator::addSolventChains(const int nrOfSolventChains,
                                      const int chainLength,
                                      const int solventAtomType)
{
  INVALIDARG_EXP_IFN(nrOfSolventChains >= 0,
                     "Number of solvent chains must be non-negative.");
  INVALIDARG_EXP_IFN(chainLength >= 0,
                     "Solvent chain length must be non-negative.");
  INVALIDARG_EXP_IFN(nrOfSolventChains == 0 || chainLength >= 1,
                     "Solvent chain length must be at least 1.");
  std::uniform_int_distribution<uint64_t> seedDist(
    0, std::numeric_limits<uint64_t>::max());
  for (int i = 0; i < nrOfSolventChains; ++i) {
    this->simplifiedUniverse.strandFrom.push_back(EMPTY_BACKGROUND);
    this->simplifiedUniverse.strandTo.push_back(EMPTY_BACKGROUND);
    this->simplifiedUniverse.strandBeadType.push_back(solventAtomType);
    this->simplifiedUniverse.beadsInStrand.push_back(chainLength);
    this->simplifiedUniverse.beadDistanceInStrand.push_back(this->beadDistance);
    this->simplifiedUniverse.meanSquaredBeadDistanceInStrand.push_back(
      this->meanSquaredBeadDistance);
    this->simplifiedUniverse.strandSeeds.push_back(
      seedDist(this->strandSeedRng));
  }
}

void
MCUniverseGenerator::addMonofunctionalStrands(
  const int nrOfStrands,
  const std::vector<int>& beadsPerChains,
  const int strandAtomType)
{
  INVALIDARG_EXP_IFN(nrOfStrands >= 0 && beadsPerChains.size() ==
                                           static_cast<size_t>(nrOfStrands),
                     "Nr of strands (" + std::to_string(nrOfStrands) +
                       ") must be equal to the number "
                       "of chainLengths (" +
                       std::to_string(beadsPerChains.size()) + ") provided.");
  requireMinLength(
    beadsPerChains, 1, "Monofunctional strand length must be at least 1.");

  std::uniform_int_distribution<uint64_t> seedDist(
    0, std::numeric_limits<uint64_t>::max());
  for (size_t i = 0; i < static_cast<size_t>(nrOfStrands); ++i) {
    this->simplifiedUniverse.strandBeadType.push_back(strandAtomType);
    this->simplifiedUniverse.beadsInStrand.push_back(beadsPerChains[i]);
    this->simplifiedUniverse.beadDistanceInStrand.push_back(this->beadDistance);
    this->simplifiedUniverse.meanSquaredBeadDistanceInStrand.push_back(
      this->meanSquaredBeadDistance);
    this->simplifiedUniverse.strandFrom.push_back(UNCONNECTED);
    this->simplifiedUniverse.strandTo.push_back(EMPTY_BACKGROUND);
    this->simplifiedUniverse.strandSeeds.push_back(
      seedDist(this->strandSeedRng));
  }

#ifndef NDEBUG
  this->validateInternalState();
#endif
}

void
MCUniverseGenerator::addMonofunctionalStrands(const int nrOfStrands,
                                              const int chainLength,
                                              const int strandAtomType)
{
  INVALIDARG_EXP_IFN(nrOfStrands >= 0, "Nr of strands must be non-negative.");
  INVALIDARG_EXP_IFN(chainLength >= 0,
                     "Monofunctional strand length must be non-negative.");
  INVALIDARG_EXP_IFN(nrOfStrands == 0 || chainLength >= 1,
                     "Monofunctional strand length must be at least 1.");
  const std::vector<int> chainLengths(static_cast<size_t>(nrOfStrands),
                                      chainLength);
  return this->addMonofunctionalStrands(
    nrOfStrands, chainLengths, strandAtomType);
}

void
MCUniverseGenerator::addStrand(const int beadsOfChain,
                               const int strandAtomType,
                               const long int connectionFrom,
                               const long int connectionTo)
{
  INVALIDARG_EXP_IFN(beadsOfChain >= 0, "Beads per chain must be positive.");
  INVALIDARG_EXP_IFN(
    connectionFrom < 0 && connectionTo < 0,
    "Only unconnected or dangling strands can be added with this method.");

  std::uniform_int_distribution<uint64_t> seedDist(
    0, std::numeric_limits<uint64_t>::max());
  this->simplifiedUniverse.strandBeadType.push_back(strandAtomType);
  this->simplifiedUniverse.beadsInStrand.push_back(beadsOfChain);
  this->simplifiedUniverse.beadDistanceInStrand.push_back(this->beadDistance);
  this->simplifiedUniverse.meanSquaredBeadDistanceInStrand.push_back(
    this->meanSquaredBeadDistance);
  this->simplifiedUniverse.strandFrom.push_back(connectionFrom);
  this->simplifiedUniverse.strandTo.push_back(connectionTo);
  this->simplifiedUniverse.strandSeeds.push_back(seedDist(this->strandSeedRng));
}

void
MCUniverseGenerator::addStrands(const int nrOfStrands,
                                const std::vector<int>& beadsPerChains,
                                const int strandAtomType)
{
  INVALIDARG_EXP_IFN(
    nrOfStrands >= 0 &&
      beadsPerChains.size() == static_cast<size_t>(nrOfStrands),
    "Inconsistent nr of strands and nr of beads per strand given.");
  requireMinLength(beadsPerChains, 0, "Beads per strand must be non-negative.");

  for (size_t strandIdx = 0; strandIdx < static_cast<size_t>(nrOfStrands);
       ++strandIdx) {
    this->addStrand(beadsPerChains[strandIdx], strandAtomType);
  }
  this->updateNeighbourListCoordinates();
}

void
MCUniverseGenerator::linkStrand(const size_t strandIdx, const double cInfinity)
{
  // validation
  validateCInfinity(cInfinity);
  INVALIDARG_EXP_IFN(strandIdx >= 0 &&
                       strandIdx < this->simplifiedUniverse.strandFrom.size(),
                     "Strand index out of range.");
  INVALIDARG_EXP_IFN(
    this->simplifiedUniverse.strandTo[strandIdx] < 0,
    "Expected second strand end of strand " + std::to_string(strandIdx) +
      " to be free, got " +
      std::to_string(this->simplifiedUniverse.strandTo[strandIdx]) +
      " for strand " + std::to_string(strandIdx) + ".");
  RUNTIME_EXP_IFN(this->nrOfAvailableCrosslinkSites > 0,
                  "No available crosslink sites left.");

  this->warnIfBoxTooSmallForStrands({ strandIdx }, cInfinity);
  this->ensureNeighbourList(cInfinity);

  // actual linking
  if (this->simplifiedUniverse.strandFrom[strandIdx] >= 0) {
    INVALIDARG_EXP_IFN(
      this->simplifiedUniverse.strandTo[strandIdx] == UNCONNECTED,
      "Expected second strand end of strand " + std::to_string(strandIdx) +
        " to be free, got " +
        std::to_string(this->simplifiedUniverse.strandTo[strandIdx]) +
        " for strand " + std::to_string(strandIdx) + ".");
    const double timesNForR02 =
      this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx] *
      cInfinity;
    // we don't have free crosslink choice
    // find one that follows the desired end-to-end distribution
    const long int partnerCrosslinker = this->findAppropriateLink(
      static_cast<size_t>(this->simplifiedUniverse.strandFrom[strandIdx]),
      static_cast<double>(this->simplifiedUniverse.beadsInStrand[strandIdx] +
                          1) *
        timesNForR02,
      this->maxDistanceProvider->getMaxDistance(
        static_cast<double>(this->simplifiedUniverse.beadsInStrand[strandIdx] +
                            1),
        cInfinity));

    RUNTIME_EXP_IFN(partnerCrosslinker >= 0,
                    "No suitable crosslink partner found.");

    const size_t partnerIdx = static_cast<size_t>(partnerCrosslinker);
    this->simplifiedUniverse.strandTo[strandIdx] = partnerCrosslinker;
    this->changeFreeSites(partnerIdx, -1);
    this->simplifiedUniverse.strandsOfXlink[partnerIdx].push_back(
      static_cast<long int>(strandIdx));
  } else {
    // sample random crosslink site
    std::discrete_distribution<long int> xlinkIdxDist(
      this->remainingCrossLinkerFunctionality.begin(),
      this->remainingCrossLinkerFunctionality.end());

    const long int matchingCrosslink = xlinkIdxDist(this->rng);
    const size_t matchingIdx = static_cast<size_t>(matchingCrosslink);

    // link to this crosslink
    this->simplifiedUniverse.strandFrom[strandIdx] = matchingCrosslink;
    this->changeFreeSites(matchingIdx, -1);
    this->simplifiedUniverse.strandsOfXlink[matchingIdx].push_back(
      static_cast<long int>(strandIdx));
  }
}

void
MCUniverseGenerator::linkStrandsCallback(
  std::function<BackTrackStatus(const MCUniverseGenerator&, long int)>
    linkingController,
  const double cInfinity)
{
  validateCInfinity(cInfinity);
#ifndef NDEBUG
  this->validateInternalState();
#endif

  // prepare sampling of partners
  const size_t nCrosslinks = this->simplifiedUniverse.xlinkTypes.size();

  std::vector<size_t> availableStrandEnds = this->findFreeStrandEnds();
  std::ranges::shuffle(availableStrandEnds, this->rng);
  this->warnIfBoxTooSmallForStrands(availableStrandEnds, cInfinity);
  this->ensureNeighbourList(cInfinity);

  // Each cross-linker is listed once per free site. Sites used up by partner
  // selection stay listed, so draws from this list are thinned below.
  std::vector<size_t> availableCrosslinkSites;
  availableCrosslinkSites.reserve(
    static_cast<size_t>(this->nrOfAvailableCrosslinkSites));
  for (size_t i = 0; i < nCrosslinks; ++i) {
    for (long int s = 0; s < this->remainingCrossLinkerFunctionality[i]; ++s) {
      availableCrosslinkSites.push_back(i);
    }
  }
  std::ranges::shuffle(availableCrosslinkSites, this->rng);
  std::vector<long int> nrOfListedSites(
    this->remainingCrossLinkerFunctionality.begin(),
    this->remainingCrossLinkerFunctionality.end());
  std::uniform_real_distribution<double> acceptanceDistribution(0., 1.);

  // one entry per step, to be able to undo them
  enum class LinkedEnd
  {
    NONE,
    FROM,
    TO
  };
  struct LinkStep
  {
    LinkedEnd linkedEnd;
    size_t strandIdx;
    size_t xlinkIdx;
    size_t nrOfSitesDrawn;
  };
  std::vector<LinkStep> history;
  std::vector<size_t> drawnSites;

  // link one strand at a time until we reach the target conversion or run out
  // of free strand ends or crosslink sites
  const size_t maxStep = availableStrandEnds.size();
  history.reserve(maxStep);
  while (history.size() < maxStep) {
    const size_t sampleIdx = history.size();
    const BackTrackStatus status =
      linkingController(*this, static_cast<long int>(maxStep - sampleIdx));
    if (status == BackTrackStatus::STOP) {
      break;
    }
    if (status == BackTrackStatus::TRACK_BACKWARD) {
      INVALIDARG_EXP_IFN(!history.empty(),
                         "Cannot track backward: there is no step to undo.");
      const LinkStep step = history.back();
      history.pop_back();
      if (step.linkedEnd != LinkedEnd::NONE) {
        (step.linkedEnd == LinkedEnd::FROM
           ? this->simplifiedUniverse.strandFrom
           : this->simplifiedUniverse.strandTo)[step.strandIdx] = UNCONNECTED;
        this->changeFreeSites(step.xlinkIdx, 1);
        this->simplifiedUniverse.strandsOfXlink[step.xlinkIdx].pop_back();
      }
      for (size_t i = 0; i < step.nrOfSitesDrawn; ++i) {
        const size_t site = drawnSites.back();
        drawnSites.pop_back();
        availableCrosslinkSites.push_back(site);
        nrOfListedSites[site] += 1;
      }
      continue;
    }
    if (this->nrOfAvailableCrosslinkSites == 0) {
      break;
    }

    const size_t strandIdx = availableStrandEnds[sampleIdx];
    LinkStep step = { LinkedEnd::NONE, strandIdx, 0, 0 };
    RUNTIME_EXP_IFN(
      this->simplifiedUniverse.strandTo[strandIdx] < 0,
      "Expected second strand end to be free, got " +
        std::to_string(this->simplifiedUniverse.strandTo[strandIdx]) +
        " for strand " + std::to_string(strandIdx) + ".");

    if (this->simplifiedUniverse.strandFrom[strandIdx] >= 0) {
      RUNTIME_EXP_IFN(
        this->simplifiedUniverse.strandTo[strandIdx] == UNCONNECTED,
        "Expected second strand end of strand " + std::to_string(strandIdx) +
          " to be free, got " +
          std::to_string(this->simplifiedUniverse.strandTo[strandIdx]) +
          " for strand " + std::to_string(strandIdx) + ".");
      // we don't have free crosslink choice
      // find one that follows the desired end-to-end distribution
      const long int partnerCrosslinker = this->findAppropriateLink(
        static_cast<size_t>(this->simplifiedUniverse.strandFrom[strandIdx]),
        static_cast<double>(this->simplifiedUniverse.beadsInStrand[strandIdx] +
                            1) *
          this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx] *
          cInfinity,
        this->maxDistanceProvider->getMaxDistance(
          static_cast<double>(
            this->simplifiedUniverse.beadsInStrand[strandIdx] + 1),
          cInfinity));

      // without any possible partner, this end stays free
      if (partnerCrosslinker >= 0) {
        step.linkedEnd = LinkedEnd::TO;
        step.xlinkIdx = static_cast<size_t>(partnerCrosslinker);
        this->simplifiedUniverse.strandTo[strandIdx] = partnerCrosslinker;
      }
    } else if (this->nrOfAvailableCrosslinkSites > 0) {
      // otherwise, randomly choose a free crosslink site: accepting a listed
      // site with probability "free sites / listed sites" of its
      // cross-linker makes all free sites equally likely
      size_t crosslinkIdx = 0;
      bool found = false;
      while (!found && !availableCrosslinkSites.empty()) {
        crosslinkIdx = availableCrosslinkSites.back();
        availableCrosslinkSites.pop_back();
        const long int nrFree =
          this->remainingCrossLinkerFunctionality[crosslinkIdx];
        const long int nrListed = nrOfListedSites[crosslinkIdx];
        found = nrFree >= nrListed || acceptanceDistribution(this->rng) *
                                          static_cast<double>(nrListed) <
                                        static_cast<double>(nrFree);
        nrOfListedSites[crosslinkIdx] -= 1;
        drawnSites.push_back(crosslinkIdx);
        step.nrOfSitesDrawn += 1;
      }
      // there are at least as many listed as free sites, and fewer steps done
      // than there were sites
      RUNTIME_EXP_IFN(found, "No more crosslink sites available.");

      step.linkedEnd = LinkedEnd::FROM;
      step.xlinkIdx = crosslinkIdx;
      this->simplifiedUniverse.strandFrom[strandIdx] =
        static_cast<long int>(crosslinkIdx);
    }

    if (step.linkedEnd != LinkedEnd::NONE) {
      this->changeFreeSites(step.xlinkIdx, -1);
      this->simplifiedUniverse.strandsOfXlink[step.xlinkIdx].push_back(
        static_cast<long int>(strandIdx));
    }
    history.push_back(step);
  }

  this->validateInternalState();
}

void
MCUniverseGenerator::linkStrandsToConversion(
  const double targetCrossLinkerConversion,
  const double cInfinity)
{
  validateCInfinity(cInfinity);
  RUNTIME_EXP_IFN(this->originalNrOfAvailableCrosslinkSites > 0,
                  "No available crosslink sites.");

  const double conversionPerBond =
    (1.0) / (static_cast<double>(this->originalNrOfAvailableCrosslinkSites));
  const double currentCrosslinkerConversion =
    this->originalNrOfAvailableCrosslinkSites > 0
      ? (1.0 - (static_cast<double>(this->nrOfAvailableCrosslinkSites) /
                static_cast<double>(this->originalNrOfAvailableCrosslinkSites)))
      : 0.0;

  INVALIDARG_EXP_IFN(
    APPROX_WITHIN(
      targetCrossLinkerConversion, currentCrosslinkerConversion, 1., 1e-6),
    "Crosslinker conversion must be between " +
      std::to_string(currentCrosslinkerConversion) + " and 1, got " +
      std::to_string(targetCrossLinkerConversion) + ".");

  const size_t potentialNewBonds = this->findFreeStrandEnds().size();
  if (currentCrosslinkerConversion +
        static_cast<double>(potentialNewBonds) * conversionPerBond + 1e-12 <
      targetCrossLinkerConversion) {
    throw std::invalid_argument(
      "A crosslinker conversion of " +
      std::to_string(targetCrossLinkerConversion) + " is not reachable with " +
      std::to_string(potentialNewBonds) + " free strand ends and " +
      std::to_string(this->nrOfAvailableCrosslinkSites) + " of " +
      std::to_string(this->originalNrOfAvailableCrosslinkSites) +
      " available crosslink sites with current conversion of " +
      std::to_string(currentCrosslinkerConversion) +
      ". Maximum possible p is " +
      std::to_string(currentCrosslinkerConversion +
                     static_cast<double>(potentialNewBonds) *
                       conversionPerBond) +
      ".");
  }

  const long int targetNrOfAvailableCrosslinkSites =
    std::lround((1.0 - targetCrossLinkerConversion) *
                static_cast<double>(this->originalNrOfAvailableCrosslinkSites));

  this->linkStrandsCallback(
    [targetNrOfAvailableCrosslinkSites](const MCUniverseGenerator& gen,
                                        long int nStrandsRemaining) {
      if (gen.nrOfAvailableCrosslinkSites <=
          targetNrOfAvailableCrosslinkSites) {
        return BackTrackStatus::STOP;
      };
      return BackTrackStatus::TRACK_FORWARD;
    },
    cInfinity);

  if (this->nrOfAvailableCrosslinkSites > targetNrOfAvailableCrosslinkSites) {
    std::cerr << "WARNING: Could not reach the crosslinker conversion of "
              << targetCrossLinkerConversion << ", only "
              << this->getCurrentCrosslinkerConversion()
              << ", since no partner was found for some strand ends."
              << std::endl;
  }
}

double
MCUniverseGenerator::estimateSolubleWeightFraction() const
{
  const CrosslinkerUniverse& cu = this->simplifiedUniverse;
  const size_t nCrosslinks = cu.xlinkTypes.size();
  const size_t nStrands = cu.strandFrom.size();

  double nTotal = static_cast<double>(nCrosslinks);
  for (size_t s = 0; s < nStrands; ++s) {
    nTotal += static_cast<double>(cu.beadsInStrand[s]);
  }
  if (nTotal <= 0.0 || nCrosslinks == 0) {
    return 1.0;
  }

  std::vector<Eigen::Vector3d> positions(nCrosslinks);
  for (size_t i = 0; i < nCrosslinks; ++i) {
    Eigen::Vector3d pos(cu.xlinkX[i], cu.xlinkY[i], cu.xlinkZ[i]);
    this->box.wrapPosition(pos);
    positions[i] = pos;
  }

  struct AdjacencyEdge
  {
    size_t to;
    Eigen::Vector3d boxOffset;
  };
  std::vector<std::vector<AdjacencyEdge>> adj(nCrosslinks);
  for (size_t s = 0; s < nStrands; ++s) {
    const long int from = cu.strandFrom[s];
    const long int to = cu.strandTo[s];
    if (from < 0 || to < 0 || from == to) {
      continue;
    }
    const size_t u = static_cast<size_t>(from);
    const size_t v = static_cast<size_t>(to);
    const Eigen::Vector3d isDist = positions[v] - positions[u];
    Eigen::Vector3d shouldBeDist = isDist;
    this->box.handlePBC(shouldBeDist);
    const Eigen::Vector3d boxOffset = shouldBeDist - isDist;
    adj[u].push_back(AdjacencyEdge{ v, boxOffset });
    adj[v].push_back(AdjacencyEdge{ u, -boxOffset });
  }

  std::vector<uint8_t> visited(nCrosslinks, 0);
  std::vector<uint8_t> nodeActive(nCrosslinks, 0);
  std::vector<Eigen::Vector3d> pot(nCrosslinks, Eigen::Vector3d::Zero());
  std::vector<size_t> queue;
  std::vector<size_t> component;
  queue.reserve(nCrosslinks);
  component.reserve(nCrosslinks);

  constexpr double kWindingTolSq = 1e-12;
  for (size_t start = 0; start < nCrosslinks; ++start) {
    if (visited[start] != 0 || adj[start].empty()) {
      continue;
    }
    visited[start] = 1;
    pot[start].setZero();
    queue.clear();
    component.clear();
    queue.push_back(start);
    component.push_back(start);

    bool componentActive = false;
    size_t head = 0;
    while (head < queue.size()) {
      const size_t u = queue[head++];
      for (const AdjacencyEdge& edge : adj[u]) {
        const Eigen::Vector3d expectedPot = pot[u] - edge.boxOffset;
        if (visited[edge.to] == 0) {
          visited[edge.to] = 1;
          pot[edge.to] = expectedPot;
          queue.push_back(edge.to);
          component.push_back(edge.to);
        } else if (!componentActive &&
                   (expectedPot - pot[edge.to]).squaredNorm() > kWindingTolSq) {
          componentActive = true;
        }
      }
    }

    if (componentActive) {
      for (const size_t node : component) {
        nodeActive[node] = 1;
      }
    }
  }

  double activeAtoms = 0.0;
  for (size_t i = 0; i < nCrosslinks; ++i) {
    if (nodeActive[i] != 0) {
      activeAtoms += 1.0;
    }
  }
  for (size_t s = 0; s < nStrands; ++s) {
    const long int from = cu.strandFrom[s];
    const long int to = cu.strandTo[s];
    const bool fromActive =
      (from >= 0) && (nodeActive[static_cast<size_t>(from)] != 0);
    const bool toActive =
      (to >= 0) && (nodeActive[static_cast<size_t>(to)] != 0);
    if (fromActive || toActive) {
      activeAtoms += static_cast<double>(cu.beadsInStrand[s]);
    }
  }

  return 1.0 - (activeAtoms / nTotal);
}

void
MCUniverseGenerator::linkStrandsToSolubleFraction(double targetSolubleFraction,
                                                  const double cInfinity)
{
  validateCInfinity(cInfinity);
  INVALIDARG_EXP_IFN(APPROX_WITHIN(targetSolubleFraction, 0., 1., 1e-8),
                     "Soluble fraction must be between 0 and 1, got " +
                       std::to_string(targetSolubleFraction) + ".");

  enum class Phase
  {
    EST_INIT,
    EST_STRIDE,
    EST_BISECT,
    MEHP_EVAL_EST,
    MEHP_BACKTRACK_EXP,
    MEHP_FORWARD_EXP,
    MEHP_BISECT,
  };

  bool initialized = false;
  Phase phase = Phase::EST_INIT;
  long int totalNrOfSteps = 0;
  long int lastStepIdx = 0;
  long int stride = 1;
  long int targetStep = 0;
  long int estLo = 0;
  long int estHi = 0;
  long int kEst = 0;
  bool hasProvenEstLo = false;
  long int mehpLo = 0;
  long int mehpHi = 0;
  long int mehpStep = 1;

  auto evaluateMehp = [](const MCUniverseGenerator& gen) -> double {
    pylimer_tools::sim::mehp::MEHPSimulator forceBalance = gen.getMEHPSimulator(
      {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
    (void)forceBalance.run();
    return forceBalance.getSolubleWeightFraction();
  };

  this->linkStrandsCallback(
    [targetSolubleFraction,
     &initialized,
     &phase,
     &totalNrOfSteps,
     &lastStepIdx,
     &stride,
     &targetStep,
     &estLo,
     &estHi,
     &kEst,
     &hasProvenEstLo,
     &mehpLo,
     &mehpHi,
     &mehpStep,
     &evaluateMehp](const MCUniverseGenerator& gen,
                    const long int nStrandsRemaining) -> BackTrackStatus {
      if (!initialized) {
        initialized = true;
        totalNrOfSteps = nStrandsRemaining;
        lastStepIdx = totalNrOfSteps - 1;
        stride = std::max<long int>(1L, totalNrOfSteps / 64L);
        targetStep = 0;
        phase = Phase::EST_INIT;
      }

      const long int done = totalNrOfSteps - nStrandsRemaining;
      // linking ends at the latest once there are no free sites anymore, which
      // can be at another step after each backtracking
      if (gen.nrOfAvailableCrosslinkSites == 0) {
        lastStepIdx = std::min(lastStepIdx, done);
        targetStep = std::min(targetStep, done);
      } else if (done >= lastStepIdx) {
        lastStepIdx = totalNrOfSteps - 1;
      }
      if (done < targetStep) {
        return BackTrackStatus::TRACK_FORWARD;
      }
      if (done > targetStep) {
        return BackTrackStatus::TRACK_BACKWARD;
      }

      // Phase 1: fast topological/PBC-winding estimate (0 MEHP calls)
      if (phase == Phase::EST_INIT) {
        const double est = gen.estimateSolubleWeightFraction();
        if (est <= targetSolubleFraction || lastStepIdx == 0) {
          kEst = 0;
          hasProvenEstLo = false;
          targetStep = 0;
          phase = Phase::MEHP_EVAL_EST;
        } else {
          estLo = 0;
          targetStep = std::min(lastStepIdx, estLo + stride);
          phase = Phase::EST_STRIDE;
          return BackTrackStatus::TRACK_FORWARD;
        }
      } else if (phase == Phase::EST_STRIDE) {
        const double est = gen.estimateSolubleWeightFraction();
        if (est <= targetSolubleFraction) {
          estHi = done;
          if (estHi - estLo <= 1) {
            kEst = estHi;
            hasProvenEstLo = true;
            targetStep = kEst;
            phase = Phase::MEHP_EVAL_EST;
          } else {
            targetStep = std::midpoint(estLo, estHi);
            phase = Phase::EST_BISECT;
            return BackTrackStatus::TRACK_BACKWARD;
          }
        } else if (done >= lastStepIdx) {
          kEst = lastStepIdx;
          hasProvenEstLo = false;
          targetStep = lastStepIdx;
          phase = Phase::MEHP_EVAL_EST;
        } else {
          estLo = done;
          targetStep = std::min(lastStepIdx, estLo + stride);
          return BackTrackStatus::TRACK_FORWARD;
        }
      } else if (phase == Phase::EST_BISECT) {
        const double est = gen.estimateSolubleWeightFraction();
        if (est <= targetSolubleFraction) {
          estHi = done;
        } else {
          estLo = done;
        }
        if (estHi - estLo <= 1) {
          kEst = estHi;
          hasProvenEstLo = true;
          targetStep = kEst;
          phase = Phase::MEHP_EVAL_EST;
          if (done < kEst) {
            return BackTrackStatus::TRACK_FORWARD;
          }
        } else {
          targetStep = std::midpoint(estLo, estHi);
          return (done < targetStep) ? BackTrackStatus::TRACK_FORWARD
                                     : BackTrackStatus::TRACK_BACKWARD;
        }
      }

      // Phase 2: exact MEHP verification & refinement
      const double wMehp = evaluateMehp(gen);
      if (APPROX_EQUAL(wMehp, targetSolubleFraction, 1e-12)) {
        return BackTrackStatus::STOP;
      }

      if (phase == Phase::MEHP_EVAL_EST) {
        if (wMehp < targetSolubleFraction) {
          if (kEst == 0 || hasProvenEstLo) {
            return BackTrackStatus::STOP;
          }
          mehpHi = done;
          mehpStep = 1;
          targetStep = std::max<long int>(0L, done - mehpStep);
          phase = Phase::MEHP_BACKTRACK_EXP;
          return BackTrackStatus::TRACK_BACKWARD;
        }
        if (done == lastStepIdx) {
          return BackTrackStatus::TRACK_FORWARD;
        }
        mehpLo = done;
        mehpStep = 1;
        targetStep = std::min(lastStepIdx, done + mehpStep);
        phase = Phase::MEHP_FORWARD_EXP;
        return BackTrackStatus::TRACK_FORWARD;
      }

      if (phase == Phase::MEHP_BACKTRACK_EXP) {
        if (wMehp > targetSolubleFraction) {
          mehpLo = done;
          if (mehpHi - mehpLo <= 1) {
            // re-linking draws new partners, so mehpHi has to be evaluated
            // again
            targetStep = mehpHi;
            mehpStep = 1;
            phase = Phase::MEHP_FORWARD_EXP;
            return BackTrackStatus::TRACK_FORWARD;
          }
          targetStep = std::midpoint(mehpLo, mehpHi);
          phase = Phase::MEHP_BISECT;
          return BackTrackStatus::TRACK_FORWARD;
        }
        if (done == 0) {
          return BackTrackStatus::STOP;
        }
        mehpHi = done;
        mehpStep = (mehpStep > done / 2) ? done : (mehpStep * 2);
        targetStep = done - mehpStep;
        return BackTrackStatus::TRACK_BACKWARD;
      }

      if (phase == Phase::MEHP_FORWARD_EXP) {
        if (wMehp < targetSolubleFraction) {
          mehpHi = done;
          if (mehpHi - mehpLo <= 1) {
            return BackTrackStatus::STOP;
          }
          targetStep = std::midpoint(mehpLo, mehpHi);
          phase = Phase::MEHP_BISECT;
          return BackTrackStatus::TRACK_BACKWARD;
        }
        if (done == lastStepIdx) {
          return BackTrackStatus::TRACK_FORWARD;
        }
        mehpLo = done;
        const long int maxStepForward = lastStepIdx - done;
        mehpStep =
          (mehpStep > maxStepForward / 2) ? maxStepForward : (mehpStep * 2);
        targetStep = done + mehpStep;
        return BackTrackStatus::TRACK_FORWARD;
      }

      // Phase::MEHP_BISECT
      if (wMehp > targetSolubleFraction) {
        mehpLo = done;
      } else {
        mehpHi = done;
      }
      if (mehpHi - mehpLo <= 1) {
        if (done == mehpHi) {
          return BackTrackStatus::STOP;
        }
        // re-linking draws new partners, so mehpHi has to be evaluated again
        targetStep = mehpHi;
        mehpStep = 1;
        phase = Phase::MEHP_FORWARD_EXP;
        return BackTrackStatus::TRACK_FORWARD;
      }
      targetStep = std::midpoint(mehpLo, mehpHi);
      return (done < targetStep) ? BackTrackStatus::TRACK_FORWARD
                                 : BackTrackStatus::TRACK_BACKWARD;
    },
    cInfinity);
}

void
MCUniverseGenerator::removeStrand(const size_t strandIdx)
{
  INVALIDARG_EXP_IFN(strandIdx < this->simplifiedUniverse.strandFrom.size(),
                     "Strand to be removed is out of range.");

  std::vector<bool> toRemove(this->simplifiedUniverse.strandFrom.size(), false);
  toRemove[strandIdx] = true;
  this->removeStrands(toRemove);
}

void
MCUniverseGenerator::removeStrands(const std::vector<bool>& toRemove)
{
  CrosslinkerUniverse& cu = this->simplifiedUniverse;
  const size_t nStrands = cu.strandFrom.size();
  INVALIDARG_EXP_IFN(toRemove.size() == nStrands,
                     "Removal mask does not match the number of strands.");

  // new index of each strand, -1 for the removed ones
  std::vector<long int> newIndex(nStrands, -1);
  long int nKept = 0;
  for (size_t i = 0; i < nStrands; ++i) {
    if (!toRemove[i]) {
      newIndex[i] = nKept++;
      continue;
    }
    // free the sites this strand occupied on its crosslinkers
    for (const long int xlink : { cu.strandFrom[i], cu.strandTo[i] }) {
      if (xlink >= 0) {
        this->changeFreeSites(static_cast<size_t>(xlink), 1);
      }
    }
  }

  std::vector<size_t> indices = indicesOfSetFlagsDescending(toRemove);
  removeRows(cu.strandFrom, indices, true, true);
  removeRows(cu.strandTo, indices, true, true);
  removeRows(cu.beadsInStrand, indices, true, true);
  removeRows(cu.strandBeadType, indices, true, true);
  removeRows(cu.beadDistanceInStrand, indices, true, true);
  removeRows(cu.meanSquaredBeadDistanceInStrand, indices, true, true);
  if (!cu.strandSeeds.empty()) {
    removeRows(cu.strandSeeds, indices, true, true);
  }

  // renumber the link from crosslinks to strands
  for (std::vector<long int>& strands : cu.strandsOfXlink) {
    size_t nStrandsOfXlink = 0;
    for (const long int strandIdx : strands) {
      const long int renumbered = newIndex[static_cast<size_t>(strandIdx)];
      if (renumbered >= 0) {
        strands[nStrandsOfXlink++] = renumbered;
      }
    }
    strands.resize(nStrandsOfXlink);
  }
}

void
MCUniverseGenerator::removeCrosslink(const size_t crosslinkIdx)
{
  INVALIDARG_EXP_IFN(crosslinkIdx < this->simplifiedUniverse.xlinkTypes.size(),
                     "Crosslink to be removed is out of range.");

  std::vector<bool> toRemove(this->simplifiedUniverse.xlinkTypes.size(), false);
  toRemove[crosslinkIdx] = true;
  this->removeCrosslinks(toRemove);
}

void
MCUniverseGenerator::removeCrosslinks(const std::vector<bool>& toRemove)
{
  CrosslinkerUniverse& cu = this->simplifiedUniverse;
  const size_t nCrosslinks = cu.xlinkTypes.size();
  INVALIDARG_EXP_IFN(toRemove.size() == nCrosslinks,
                     "Removal mask does not match the number of crosslinks.");

  std::vector<long int> newIndex(nCrosslinks, -1);
  long int nKept = 0;
  for (size_t i = 0; i < nCrosslinks; ++i) {
    if (!toRemove[i]) {
      newIndex[i] = nKept++;
    }
  }

  // validate before modifying anything
  for (size_t i = 0; i < cu.strandFrom.size(); ++i) {
    for (const long int end : { cu.strandFrom[i], cu.strandTo[i] }) {
      INVALIDARG_EXP_IFN(end < 0 || newIndex[static_cast<size_t>(end)] >= 0,
                         "The to-be removed crosslink is still connected.");
    }
  }

  // re-connect the strands to account for the removed crosslinks
  for (size_t i = 0; i < cu.strandFrom.size(); ++i) {
    for (long int* end : { &cu.strandFrom[i], &cu.strandTo[i] }) {
      if (*end >= 0) {
        *end = newIndex[static_cast<size_t>(*end)];
      }
    }
  }

  // adjust sum of available crosslink sites
  for (size_t i = 0; i < nCrosslinks; ++i) {
    if (toRemove[i]) {
      const long int remaining = this->remainingCrossLinkerFunctionality[i];
      this->nrOfAvailableCrosslinkSites -= remaining;
      this->originalNrOfAvailableCrosslinkSites -=
        remaining + static_cast<long int>(cu.strandsOfXlink[i].size());
    }
  }

  std::vector<size_t> indices = indicesOfSetFlagsDescending(toRemove);
  removeRows(cu.xlinkTypes, indices, true, true);
  removeRows(cu.xlinkChainId, indices, true, true);
  removeRows(cu.xlinkX, indices, true, true);
  removeRows(cu.xlinkY, indices, true, true);
  removeRows(cu.xlinkZ, indices, true, true);
  removeRows(cu.strandsOfXlink, indices, true, true);
  removeRows(this->remainingCrossLinkerFunctionality, indices, true, true);
  this->updateNeighbourListCoordinates();
}

void
MCUniverseGenerator::removeSolubleFraction(const bool rescale)
{
  const size_t nAtomsTotal = this->getCurrentNrOfAtoms();
  const size_t nStrands = this->simplifiedUniverse.strandFrom.size();

  // Record free strands without mutating state until force relaxation succeeds
  std::vector<bool> isFreeStrand(nStrands, false);
  std::vector<size_t> nonFreeStrandIndices;
  nonFreeStrandIndices.reserve(nStrands);
  for (size_t i = 0; i < nStrands; ++i) {
    if (this->simplifiedUniverse.strandFrom[i] < 0 &&
        this->simplifiedUniverse.strandTo[i] < 0) {
      isFreeStrand[i] = true;
    } else {
      nonFreeStrandIndices.push_back(i);
    }
  }

  const pylimer_tools::sim::mehp::MEHPNetwork forceRelaxationNetwork =
    this->getMEHPNetwork({}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  pylimer_tools::sim::mehp::MEHPSimulator forceRelaxer(forceRelaxationNetwork);
  forceRelaxer.configAssumeNetworkIsComplete(true);
  (void)forceRelaxer.run();

  const std::pair<Eigen::ArrayXb, Eigen::ArrayXb> activeComponents =
    forceRelaxer.getNetwork().findSpringsAndLinksClusteredToActive(
      forceRelaxer.getCurrentDisplacements(), 1e-4, false);
  const Eigen::ArrayXb& activeSprings = activeComponents.first;
  const Eigen::ArrayXb& activeNodes = activeComponents.second;

  RUNTIME_EXP_IFN(activeNodes.count() > 0,
                  "No active nodes found during force relaxation. "
                  "Removing soluble fraction does not make sense.");
  // now that we know which springs and nodes are soluble,
  // we can remove them
  RUNTIME_EXP_IFN(static_cast<size_t>(activeSprings.size()) ==
                    nonFreeStrandIndices.size(),
                  "Number of springs does not match the number of non-free "
                  "strands. Therefore, the mapping would be incorrect.");

  std::vector<bool> isSolubleStrand = isFreeStrand;
  for (size_t i = 0; i < nonFreeStrandIndices.size(); ++i) {
    isSolubleStrand[nonFreeStrandIndices[i]] =
      !activeSprings[static_cast<Eigen::Index>(i)];
  }
  this->removeStrands(isSolubleStrand);
  // then, remove the w_sol crosslinks
  std::vector<bool> isSolubleXlink(this->simplifiedUniverse.xlinkTypes.size());
  for (size_t i = 0; i < isSolubleXlink.size(); ++i) {
    assert(forceRelaxationNetwork.oldAtomIds(static_cast<Eigen::Index>(i)) ==
           static_cast<Eigen::Index>(i));
    isSolubleXlink[i] = !activeNodes[static_cast<Eigen::Index>(i)];
  }
  this->removeCrosslinks(isSolubleXlink);

  // finally, rescale the box if requested
  if (rescale) {
    const size_t newNrOfAtoms = this->getCurrentNrOfAtoms();
    const double scalingFactor = std::cbrt(static_cast<double>(newNrOfAtoms) /
                                           static_cast<double>(nAtomsTotal));
    this->box.applyDeformationGradient(scalingFactor *
                                       Eigen::Matrix3d::Identity());
    this->distX =
      std::uniform_real_distribution<double>(0.0, this->box.getLx());
    this->distY =
      std::uniform_real_distribution<double>(0.0, this->box.getLy());
    this->distZ =
      std::uniform_real_distribution<double>(0.0, this->box.getLz());
    for (size_t i = 0; i < this->simplifiedUniverse.xlinkTypes.size(); ++i) {
      this->simplifiedUniverse.xlinkX[i] *= scalingFactor;
      this->simplifiedUniverse.xlinkY[i] *= scalingFactor;
      this->simplifiedUniverse.xlinkZ[i] *= scalingFactor;
    }
  }
  this->resetNeighbourList();
}

pylimer_tools::sim::mehp::MEHPNetwork
MCUniverseGenerator::getMEHPNetwork(
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
    entanglements,
  const pylimer_tools::sim::mehp::EntanglementMode entanglementMode,
  const bool removeDanglingChains,
  const bool includeFreeChains) const
{
  pylimer_tools::sim::mehp::MEHPNetwork net =
    pylimer_tools::sim::mehp::MEHPNetwork::fromCrosslinkerUniverse(
      this->box,
      this->simplifiedUniverse,
      entanglements,
      entanglementMode,
      removeDanglingChains,
      includeFreeChains);
  net.defaultBondLength = this->beadDistance;
  net.defaultR02 = this->meanSquaredBeadDistance;
  return net;
}

pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
MCUniverseGenerator::sampleEntanglements(
  const size_t nrOfEntanglementsToSample,
  const double upperCutoff,
  const double lowerCutoff,
  const size_t minimumNrOfEntanglements,
  const double sameStrandCutoff,
  const std::string& seed,
  const bool filterDanglingAndSoluble) const
{
  return this->sampleEntanglements(
    nrOfEntanglementsToSample,
    upperCutoff,
    lowerCutoff,
    minimumNrOfEntanglements,
    sameStrandCutoff,
    seed,
    filterDanglingAndSoluble ? pylimer_tools::topo::entanglement_detection::
                                 EntanglementFilteringMode::OMIT_INACTIVE
                             : pylimer_tools::topo::entanglement_detection::
                                 EntanglementFilteringMode::NONE);
}

pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
MCUniverseGenerator::sampleEntanglements(
  const size_t nrOfEntanglementsToSample,
  const double upperCutoff,
  const double lowerCutoff,
  const size_t minimumNrOfEntanglements,
  const double sameStrandCutoff,
  const std::string& seed,
  const pylimer_tools::topo::entanglement_detection::EntanglementFilteringMode
    filteringMode) const
{
  const std::string effectiveSeed =
    seed.empty() ? this->getCurrentSeed() : seed;
  return pylimer_tools::topo::entanglement_detection::
    randomlyFindEntanglementsOnDemand(this->box,
                                      this->simplifiedUniverse,
                                      nrOfEntanglementsToSample,
                                      upperCutoff,
                                      lowerCutoff,
                                      minimumNrOfEntanglements,
                                      sameStrandCutoff,
                                      effectiveSeed,
                                      filteringMode,
                                      static_cast<int>(this->nMcSteps),
                                      this->chainEquilibrationMode);
}

pylimer_tools::sim::mehp::MEHPSimulator
MCUniverseGenerator::getMEHPSimulator(
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
    entanglements,
  const pylimer_tools::sim::mehp::EntanglementMode entanglementMode,
  std::shared_ptr<pylimer_tools::sim::mehp::MEHPForceEvaluator> evaluator,
  const bool is2D,
  const int crossLinkerType,
  const bool removeDanglingChains,
  const bool includeFreeChains) const
{
  pylimer_tools::sim::mehp::MEHPNetwork net = this->getMEHPNetwork(
    entanglements, entanglementMode, removeDanglingChains, includeFreeChains);
  return pylimer_tools::sim::mehp::MEHPSimulator(
    std::move(net), std::move(evaluator), is2D, crossLinkerType);
}

pylimer_tools::sim::mehp::MEHPSimulator
MCUniverseGenerator::getMEHPSimulator(
  const size_t nrOfEntanglementsToSample,
  const double upperCutoff,
  const double lowerCutoff,
  const size_t minimumNrOfEntanglements,
  const double sameStrandCutoff,
  const std::string& seed,
  const pylimer_tools::topo::entanglement_detection::EntanglementFilteringMode
    filteringMode,
  const pylimer_tools::sim::mehp::EntanglementMode entanglementMode,
  std::shared_ptr<pylimer_tools::sim::mehp::MEHPForceEvaluator> evaluator,
  const bool is2D,
  const int crossLinkerType) const
{
  if (entanglementMode == pylimer_tools::sim::mehp::EntanglementMode::NONE) {
    return this->getMEHPSimulator(
      {}, entanglementMode, std::move(evaluator), is2D, crossLinkerType);
  }
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
    entanglements = this->sampleEntanglements(nrOfEntanglementsToSample,
                                              upperCutoff,
                                              lowerCutoff,
                                              minimumNrOfEntanglements,
                                              sameStrandCutoff,
                                              seed,
                                              filteringMode);
  return this->getMEHPSimulator(entanglements,
                                entanglementMode,
                                std::move(evaluator),
                                is2D,
                                crossLinkerType);
}

void
MCUniverseGenerator::relaxCrosslinks(const bool assumeBoxLargeEnough)
{
  pylimer_tools::sim::mehp::MEHPNetwork net = this->getMEHPNetwork(
    {}, pylimer_tools::sim::mehp::EntanglementMode::NONE, false, true);
  net.assumeBoxLargeEnough = assumeBoxLargeEnough;
  pylimer_tools::sim::mehp::MEHPSimulator forceRelaxer(net);
  pylimer_tools::sim::mehp::MEHPLinearSolverConfig config;
  config.solver = pylimer_tools::sim::mehp::SLESolver::AUTO;
  config.residualReduction = 1e-12;
  config.maxIterations = 250000;
  config.nonConvergenceBehaviour =
    pylimer_tools::sim::mehp::NonConvergenceBehaviour::RETURN;
  const pylimer_tools::sim::mehp::MEHPSolveResult solveResult =
    forceRelaxer.run(config);
  if (solveResult.exitReason ==
      pylimer_tools::sim::mehp::ExitReason::MAX_STEPS) {
    pylimer_tools::sim::mehp::MEHPNonlinearSolverConfig fallbackConfig;
    fallbackConfig.maxNrOfSteps = 250000;
    fallbackConfig.xtol = 1e-12;
    fallbackConfig.ftol = 1e-9;
    (void)forceRelaxer.run(fallbackConfig);
  }

  const Eigen::VectorXd relaxedCoords = forceRelaxer.getCoordinates();
  const size_t nCrosslinks = this->simplifiedUniverse.xlinkTypes.size();
  RUNTIME_EXP_IFN(forceRelaxer.getNrOfNodes() >= nCrosslinks,
                  "Expected force relaxation to preserve crosslinks.");
  for (size_t i = 0; i < nCrosslinks; ++i) {
    const Eigen::Index iIdx = static_cast<Eigen::Index>(i);
    this->simplifiedUniverse.xlinkX[i] = relaxedCoords(3 * iIdx + 0);
    this->simplifiedUniverse.xlinkY[i] = relaxedCoords(3 * iIdx + 1);
    this->simplifiedUniverse.xlinkZ[i] = relaxedCoords(3 * iIdx + 2);
  }
  this->updateNeighbourListCoordinates();
}

size_t
MCUniverseGenerator::getCurrentNrOfAtoms() const
{
  // not std::reduce, which may add elements to each other, as int: overflow
  return std::accumulate(this->simplifiedUniverse.beadsInStrand.begin(),
                         this->simplifiedUniverse.beadsInStrand.end(),
                         this->simplifiedUniverse.xlinkTypes.size());
}

size_t
MCUniverseGenerator::getCurrentNrOfBonds() const
{
  size_t nBondsTotal = 0;
  for (size_t strandIdx = 0;
       strandIdx < this->simplifiedUniverse.strandFrom.size();
       ++strandIdx) {
    const size_t nBeads =
      static_cast<size_t>(this->simplifiedUniverse.beadsInStrand[strandIdx]);
    const long int from = this->simplifiedUniverse.strandFrom[strandIdx];
    const long int to = this->simplifiedUniverse.strandTo[strandIdx];
    if (nBeads > 0) {
      nBondsTotal += nBeads - 1;
      if (to >= 0) {
        nBondsTotal += 1;
      }
    }
    if (from >= 0) {
      nBondsTotal += 1;
    }
  }
  return nBondsTotal;
}

double
MCUniverseGenerator::getCurrentCrosslinkerConversion() const
{
  if (this->originalNrOfAvailableCrosslinkSites == 0) {
    return 0.;
  }
  return 1. - (static_cast<double>(this->nrOfAvailableCrosslinkSites) /
               static_cast<double>(this->originalNrOfAvailableCrosslinkSites));
}

size_t
MCUniverseGenerator::countStrandEnds(const long int state) const
{
  return static_cast<size_t>(
    std::ranges::count(this->simplifiedUniverse.strandFrom, state) +
    std::ranges::count(this->simplifiedUniverse.strandTo, state));
}

double
MCUniverseGenerator::getCurrentStrandsConversion() const
{
  const size_t nConnectableEnds =
    2 * this->simplifiedUniverse.strandFrom.size() -
    this->countStrandEnds(EMPTY_BACKGROUND);
  if (nConnectableEnds == 0) {
    return 0.;
  }
  return 1. - (static_cast<double>(this->countStrandEnds(UNCONNECTED)) /
               static_cast<double>(nConnectableEnds));
}

void
MCUniverseGenerator::validateInternalState() const
{
  RUNTIME_EXP_IFN(
    all_equal(this->simplifiedUniverse.strandFrom.size(),
              this->simplifiedUniverse.strandTo.size(),
              this->simplifiedUniverse.beadsInStrand.size(),
              this->simplifiedUniverse.beadDistanceInStrand.size(),
              this->simplifiedUniverse.meanSquaredBeadDistanceInStrand.size(),
              this->simplifiedUniverse.strandSeeds.size()),
    "Inconsistent sizes in simplified universe.");
  RUNTIME_EXP_IFN(all_equal(this->simplifiedUniverse.xlinkTypes.size(),
                            this->simplifiedUniverse.xlinkX.size(),
                            this->simplifiedUniverse.xlinkY.size(),
                            this->simplifiedUniverse.xlinkZ.size(),
                            this->remainingCrossLinkerFunctionality.size(),
                            this->simplifiedUniverse.xlinkChainId.size()),
                  "Inconsistent sizes in simplified universe.");

  const long int nCrosslinks =
    static_cast<long int>(this->simplifiedUniverse.xlinkX.size());
  const long int nrOfAvailableSites =
    std::accumulate(this->remainingCrossLinkerFunctionality.begin(),
                    this->remainingCrossLinkerFunctionality.end(),
                    0L);

  RUNTIME_EXP_IFN(this->nrOfAvailableCrosslinkSites == nrOfAvailableSites,
                  "Inconsistent nr of crosslink sites.");

  for (size_t xlinkIdx = 0; xlinkIdx < static_cast<size_t>(nCrosslinks);
       ++xlinkIdx) {
    const long int xlinkIdxSigned = static_cast<long int>(xlinkIdx);
    for (const long int subStrandIdx :
         this->simplifiedUniverse.strandsOfXlink[xlinkIdx]) {
      const size_t subStrand = static_cast<size_t>(subStrandIdx);
      RUNTIME_EXP_IFN(
        this->simplifiedUniverse.strandFrom[subStrand] == xlinkIdxSigned ||
          this->simplifiedUniverse.strandTo[subStrand] == xlinkIdxSigned,
        "Inconsistent links int list of crosslinks <> strands.");
    }
    if (xlinkIdx > 0) {
      RUNTIME_EXP_IFN(
        this->simplifiedUniverse.xlinkChainId[xlinkIdx] >=
          this->simplifiedUniverse.xlinkChainId[xlinkIdx - 1],
        "Expected the chain ID to increase with crosslink index.");
    }
  }
  for (size_t strandIdx = 0;
       strandIdx < this->simplifiedUniverse.strandFrom.size();
       ++strandIdx) {
    RUNTIME_EXP_IFN(this->simplifiedUniverse.beadsInStrand[strandIdx] >= 0,
                    "Expected a positive number of beads per strand.");
    RUNTIME_EXP_IFN(this->simplifiedUniverse.strandFrom[strandIdx] <
                      nCrosslinks,
                    "Expected a valid crosslink index as a strand origin.");
    RUNTIME_EXP_IFN(
      this->simplifiedUniverse.strandTo[strandIdx] < nCrosslinks,
      "Expected a valid crosslink index as a strand destination.");

    if (this->simplifiedUniverse.beadsInStrand[strandIdx] == 0) {
      RUNTIME_EXP_IFN(this->simplifiedUniverse.strandFrom[strandIdx] >= 0 &&
                        this->simplifiedUniverse.strandTo[strandIdx] >= 0,
                      "Expected a valid crosslink index as a strand "
                      "origin and destination for empty length strands.");
    }
  }

  if (!this->freeSitesPerBucket.empty()) {
    RUNTIME_EXP_IFN(this->computeFreeSitesPerBucket() ==
                      this->freeSitesPerBucket,
                    "Free sites per bucket are outdated.");
  }
}

void
MCUniverseGenerator::linkStrandToCrosslink(const size_t strandIdx,
                                           const size_t crosslinkIdx,
                                           const bool ignoreInexistent)
{
  INVALIDARG_EXP_IFN(
    strandIdx < this->simplifiedUniverse.strandFrom.size(),
    "The strand index " + std::to_string(strandIdx) +
      " is out of bounds, only " +
      std::to_string(this->simplifiedUniverse.strandFrom.size()) +
      " strands have been registered.");
  INVALIDARG_EXP_IFN(
    this->simplifiedUniverse.strandFrom[strandIdx] == UNCONNECTED ||
      this->simplifiedUniverse.strandTo[strandIdx] == UNCONNECTED,
    "Require one end to be free to be connected to");
  if (!ignoreInexistent) {
    INVALIDARG_EXP_IFN(crosslinkIdx <
                         this->remainingCrossLinkerFunctionality.size(),
                       "The chosen crosslink " + std::to_string(crosslinkIdx) +
                         " does not exist.");
    INVALIDARG_EXP_IFN(this->remainingCrossLinkerFunctionality[crosslinkIdx] >
                         0,
                       "The crosslink " + std::to_string(crosslinkIdx) +
                         " is already fully linked.");
    this->changeFreeSites(crosslinkIdx, -1);
    this->simplifiedUniverse.strandsOfXlink[crosslinkIdx].push_back(
      static_cast<long int>(strandIdx));
  }

  if (this->simplifiedUniverse.strandFrom[strandIdx] == UNCONNECTED) {
    this->simplifiedUniverse.strandFrom[strandIdx] =
      static_cast<long int>(crosslinkIdx);
  } else {
    INVALIDARG_EXP_IFN(
      this->simplifiedUniverse.strandFrom[strandIdx] >= 0,
      "Strands are required to have the first end be connected first.");
    this->simplifiedUniverse.strandTo[strandIdx] =
      static_cast<long int>(crosslinkIdx);
  }
}

std::vector<size_t>
MCUniverseGenerator::addXlinkAtoms(const int nrOfAtomsToAdd,
                                   const int atomType,
                                   const Eigen::VectorXd& coordinates)
{
  INVALIDARG_EXP_IFN(coordinates.size() % 3 == 0,
                     "Coordinates must have a size multiple of 3");
  INVALIDARG_EXP_IFN(coordinates.size() / 3 == nrOfAtomsToAdd,
                     "Coordinates must match the promised number of atoms");
  const size_t nToAdd = static_cast<size_t>(nrOfAtomsToAdd);
  const size_t currentNrOfJunctions = this->simplifiedUniverse.xlinkX.size();
  this->simplifiedUniverse.xlinkChainId.reserve(currentNrOfJunctions + nToAdd);
  this->simplifiedUniverse.xlinkTypes.reserve(currentNrOfJunctions + nToAdd);
  this->simplifiedUniverse.xlinkX.reserve(currentNrOfJunctions + nToAdd);
  this->simplifiedUniverse.xlinkY.reserve(currentNrOfJunctions + nToAdd);
  this->simplifiedUniverse.xlinkZ.reserve(currentNrOfJunctions + nToAdd);

  std::vector<size_t> indicesAdded;
  indicesAdded.reserve(nToAdd);
  const int firstChainId = this->getNextXlinkChainId();

  for (size_t i = 0; i < nToAdd; ++i) {
    const Eigen::Index iIdx = static_cast<Eigen::Index>(i);
    this->simplifiedUniverse.xlinkTypes.push_back(atomType);
    indicesAdded.push_back(currentNrOfJunctions + i);

    this->simplifiedUniverse.xlinkX.push_back(coordinates(3 * iIdx));
    this->simplifiedUniverse.xlinkY.push_back(coordinates(3 * iIdx + 1));
    this->simplifiedUniverse.xlinkZ.push_back(coordinates(3 * iIdx + 2));

    this->simplifiedUniverse.xlinkChainId.push_back(firstChainId +
                                                    static_cast<int>(i));
    this->simplifiedUniverse.strandsOfXlink.push_back({});
  }

  return indicesAdded;
}

Eigen::VectorXd
MCUniverseGenerator::generateRandomWhitePositions(const int nSamples)
{
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(3 * nSamples);
  const bool useBoxFractional =
    !this->box.isOrthogonal() || !this->box.getOrigin().isZero();
  std::uniform_real_distribution<double> unitDist(0.0, 1.0);

  for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(nSamples); ++i) {
    if (useBoxFractional) {
      coordinates.segment<3>(3 * i) = this->box.fromFractional(Eigen::Vector3d(
        unitDist(this->rng), unitDist(this->rng), unitDist(this->rng)));
    } else {
      coordinates(3 * i) = this->distX(this->rng);
      coordinates(3 * i + 1) = this->distY(this->rng);
      coordinates(3 * i + 2) = this->distZ(this->rng);
    }
  }

  return coordinates;
}

Eigen::VectorXd
MCUniverseGenerator::generateRandomBluePositions(const int nSamples)
{
  if (nSamples <= 0) {
    return Eigen::VectorXd(0);
  }
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(3 * nSamples);
  const bool boxIsOrthogonal = this->box.isOrthogonal();
  const bool useBoxFractional =
    !boxIsOrthogonal || !this->box.getOrigin().isZero();
  std::uniform_real_distribution<double> unitDist(0.0, 1.0);

  auto drawSample = [&]() -> Eigen::Vector3d {
    if (useBoxFractional) {
      return this->box.fromFractional(Eigen::Vector3d(
        unitDist(this->rng), unitDist(this->rng), unitDist(this->rng)));
    }
    return Eigen::Vector3d(
      this->distX(this->rng), this->distY(this->rng), this->distZ(this->rng));
  };

  const Eigen::Vector3d boxL = this->box.getL();
  const double Lx = boxL[0];
  const double Ly = boxL[1];
  const double Lz = boxL[2];
  const double invLx = 1.0 / Lx;
  const double invLy = 1.0 / Ly;
  const double invLz = 1.0 / Lz;
  const double volume = this->box.getVolume();
  const bool canUseGrid = std::isfinite(volume) && volume > 0.0;

  auto distSqFunc = [&](const Eigen::Vector3d& a,
                        const Eigen::Index k) -> double {
    if (boxIsOrthogonal) {
      double dx = coordinates(3 * k) - a[0];
      double dy = coordinates(3 * k + 1) - a[1];
      double dz = coordinates(3 * k + 2) - a[2];
      dx -= Lx * std::rint(dx * invLx);
      dy -= Ly * std::rint(dy * invLy);
      dz -= Lz * std::rint(dz * invLz);
      return dx * dx + dy * dy + dz * dz;
    }
    Eigen::Vector3d diff(coordinates(3 * k) - a[0],
                         coordinates(3 * k + 1) - a[1],
                         coordinates(3 * k + 2) - a[2]);
    this->box.handlePBC(diff);
    return diff.squaredNorm();
  };

  constexpr Eigen::Index kGridStart = 64;
  constexpr size_t kMaxGridCells = 4000000;
  PeriodicGridGeometry grid;
  std::vector<int> cellHead;
  std::vector<int> nextSample(static_cast<size_t>(nSamples), -1);
  Eigen::Index gridRebuildAt = kGridStart;
  bool gridActive = false;

  auto cellIndexOf = [&](const Eigen::Vector3d& pos) -> size_t {
    if (grid.isOrthogonal) {
      return grid.cellIndexOrthogonal(pos[0], pos[1], pos[2]);
    }
    return grid.cellIndexTriclinic(pos);
  };

  auto rebuildGrid = [&](const Eigen::Index count) -> void {
    const size_t targetCount = static_cast<size_t>(count);
    const double targetCellSize =
      std::cbrt(volume / static_cast<double>(targetCount));
    const size_t maxCells =
      std::clamp<size_t>(targetCount * 2, 1, kMaxGridCells);
    const std::array<size_t, 3> dims = computePeriodicGridDims(
      this->box.getReducedPerpendicularThicknesses(), targetCellSize, maxCells);
    grid = PeriodicGridGeometry(this->box, dims);
    cellHead.assign(grid.totalCells, -1);
    for (Eigen::Index k = 0; k < count; ++k) {
      const size_t c = cellIndexOf(coordinates.segment<3>(3 * k));
      nextSample[static_cast<size_t>(k)] = cellHead[c];
      cellHead[c] = static_cast<int>(k);
    }
    gridActive = true;
    const size_t nSamplesU = static_cast<size_t>(nSamples);
    gridRebuildAt = (targetCount > nSamplesU / 8)
                      ? static_cast<Eigen::Index>(nSamplesU) + 1
                      : static_cast<Eigen::Index>(targetCount * 8);
  };

  auto periodicCellDist = [](const long int w,
                             const long int c,
                             const long int n) noexcept -> long int {
    const long int d = std::abs(w - c);
    return std::min(d, n - d);
  };

  // blue noise (Mitchell's best-candidate algorithm)
  // inspiration:
  // https://github.com/Atrix256/RandomCode/blob/master/Mitchell/Source.cpp
  for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(nSamples); ++i) {
    if (i == 0) {
      coordinates.segment<3>(0) = drawSample();
      continue;
    }

    if (canUseGrid && i == gridRebuildAt) {
      rebuildGrid(i);
    }

    const size_t numCandidates =
      std::min<size_t>(static_cast<size_t>(i) + 1,
                       500); // decrease the multiplier to speed things up
    // draw all candidates upfront (serially, to keep the RNG stream unchanged)
    std::vector<Eigen::Vector3d> candidates(numCandidates);
    for (size_t j = 0; j < numCandidates; ++j) {
      candidates[j] = drawSample();
    }

    // Pick the candidate with the largest squared distance to its closest
    // sample; on ties, the first one. Evaluating a candidate stops as soon as
    // it cannot beat the best so far in its thread, which does not change the
    // result.
    double bestDistSq = -1.0;
    size_t bestIdx = 0;
#ifdef OPENMP_FOUND
#pragma omp parallel if (numCandidates >= 256 && static_cast<size_t>(i) >= 256)
#endif
    {
      double localBestDistSq = -1.0;
      size_t localBestIdx = 0;
#ifdef OPENMP_FOUND
#pragma omp for schedule(static) nowait
#endif
      for (size_t j = 0; j < numCandidates; ++j) {
        const Eigen::Vector3d& candidate = candidates[j];
        double minDistSq = std::numeric_limits<double>::infinity();
        bool pruned = false;

        if (!gridActive) {
          for (Eigen::Index k = 0; k < i; ++k) {
            const double d2 = distSqFunc(candidate, k);
            if (d2 <= localBestDistSq) {
              pruned = true;
              break;
            }
            if (d2 < minDistSq) {
              minDistSq = d2;
            }
          }
        } else {
          const Eigen::Array3d frac = grid.wrappedFractional(candidate);
          const Eigen::Vector3d rel = (frac * grid.perpL).matrix();
          const long int nx = static_cast<long int>(grid.nCells[0]);
          const long int ny = static_cast<long int>(grid.nCells[1]);
          const long int nz = static_cast<long int>(grid.nCells[2]);
          const size_t candFlat = cellIndexOf(candidate);
          const size_t cxU = candFlat % grid.nCells[0];
          const size_t remFlat = candFlat / grid.nCells[0];
          const size_t cyU = remFlat % grid.nCells[1];
          const size_t czU = remFlat / grid.nCells[1];
          const long int cx = static_cast<long int>(cxU);
          const long int cy = static_cast<long int>(cyU);
          const long int cz = static_cast<long int>(czU);

          auto scanCell = [&](const size_t cellIdx) -> void {
            for (int k = cellHead[cellIdx]; k >= 0;
                 k = nextSample[static_cast<size_t>(k)]) {
              const double d2 =
                distSqFunc(candidate, static_cast<Eigen::Index>(k));
              if (d2 <= localBestDistSq) {
                pruned = true;
                return;
              }
              if (d2 < minDistSq) {
                minDistSq = d2;
              }
            }
          };

          auto minCellGap = [&](const size_t ic,
                                const size_t d) noexcept -> double {
            const Eigen::Index dIdx = static_cast<Eigen::Index>(d);
            const double r = rel[dIdx];
            const double cw = grid.cellWidth[dIdx];
            const double L = grid.perpL[dIdx];
            const double lo = static_cast<double>(ic) * cw;
            const double hi = static_cast<double>(ic + 1) * cw;
            if (r >= lo && r <= hi) {
              return 0.0;
            }
            const double gapDirect = (r < lo) ? (lo - r) : (r - hi);
            const double gapWrapped = (r < lo) ? (r + L - hi) : (lo + L - r);
            const double margin = 1e-12 * L + 1e-14;
            return std::max(0.0, std::min(gapDirect, gapWrapped) - margin);
          };

          // 1. Scan initial 3x3x3 neighborhood (no duplicate cell visits)
          const long int loZ0 = (nz <= 3) ? 0 : (cz - 1);
          const long int hiZ0 = (nz <= 3) ? (nz - 1) : (cz + 1);
          const long int loY0 = (ny <= 3) ? 0 : (cy - 1);
          const long int hiY0 = (ny <= 3) ? (ny - 1) : (cy + 1);
          const long int loX0 = (nx <= 3) ? 0 : (cx - 1);
          const long int hiX0 = (nx <= 3) ? (nx - 1) : (cx + 1);
          for (long int iz = loZ0; iz <= hiZ0 && !pruned; ++iz) {
            const size_t wz = wrapCellIndex(iz, grid.nCells[2]);
            for (long int iy = loY0; iy <= hiY0 && !pruned; ++iy) {
              const size_t wy = wrapCellIndex(iy, grid.nCells[1]);
              for (long int ix = loX0; ix <= hiX0 && !pruned; ++ix) {
                const size_t wx = wrapCellIndex(ix, grid.nCells[0]);
                scanCell(grid.flatIndex(wx, wy, wz));
              }
            }
          }

          // 2. If 3x3x3 was empty, expand shell-by-shell until a sample is
          // found or the whole grid is covered.
          long int visitedShell = 1;
          while (!pruned && !std::isfinite(minDistSq)) {
            if (isFullStencilAxis(visitedShell, nx) &&
                isFullStencilAxis(visitedShell, ny) &&
                isFullStencilAxis(visitedShell, nz)) {
              break;
            }
            const long int shell = visitedShell + 1;
            const bool fullZ = isFullStencilAxis(shell, nz);
            const bool fullY = isFullStencilAxis(shell, ny);
            const bool fullX = isFullStencilAxis(shell, nx);
            const long int loZ = fullZ ? 0 : (cz - shell);
            const long int hiZ = fullZ ? (nz - 1) : (cz + shell);
            const long int loY = fullY ? 0 : (cy - shell);
            const long int hiY = fullY ? (ny - 1) : (cy + shell);
            const long int loX = fullX ? 0 : (cx - shell);
            const long int hiX = fullX ? (nx - 1) : (cx + shell);
            for (long int iz = loZ; iz <= hiZ && !pruned; ++iz) {
              const size_t wz = wrapCellIndex(iz, grid.nCells[2]);
              const bool zInPrev =
                periodicCellDist(static_cast<long int>(wz), cz, nz) <=
                visitedShell;
              for (long int iy = loY; iy <= hiY && !pruned; ++iy) {
                const size_t wy = wrapCellIndex(iy, grid.nCells[1]);
                const bool yzInPrev =
                  zInPrev &&
                  periodicCellDist(static_cast<long int>(wy), cy, ny) <=
                    visitedShell;
                for (long int ix = loX; ix <= hiX && !pruned; ++ix) {
                  const size_t wx = wrapCellIndex(ix, grid.nCells[0]);
                  if (yzInPrev &&
                      periodicCellDist(static_cast<long int>(wx), cx, nx) <=
                        visitedShell) {
                    continue;
                  }
                  scanCell(grid.flatIndex(wx, wy, wz));
                }
              }
            }
            visitedShell = shell;
          }

          // 3. Scan any remaining cells within normalExtentCellRange that were
          // not already covered by visitedShell.
          const bool gridCovered = isFullStencilAxis(visitedShell, nx) &&
                                   isFullStencilAxis(visitedShell, ny) &&
                                   isFullStencilAxis(visitedShell, nz);
          if (!pruned && !gridCovered && std::isfinite(minDistSq)) {
            const double searchRadius = std::sqrt(minDistSq);
            const AxisCellRange range = grid.normalExtentCellRange(
              rel, Eigen::Vector3d::Constant(searchRadius), true, true);
            for (long int iz = range.lo[2]; iz <= range.hi[2] && !pruned;
                 ++iz) {
              const size_t wz = wrapCellIndex(iz, grid.nCells[2]);
              const double gz = minCellGap(wz, 2);
              const double gz2 = gz * gz;
              if (gz2 >= minDistSq) {
                continue;
              }
              const bool zInPrev =
                periodicCellDist(static_cast<long int>(wz), cz, nz) <=
                visitedShell;
              for (long int iy = range.lo[1]; iy <= range.hi[1] && !pruned;
                   ++iy) {
                const size_t wy = wrapCellIndex(iy, grid.nCells[1]);
                const double gy = minCellGap(wy, 1);
                const double gzy2 =
                  grid.isOrthogonal ? (gz2 + gy * gy) : (gy * gy);
                if (gzy2 >= minDistSq) {
                  continue;
                }
                const bool yzInPrev =
                  zInPrev &&
                  periodicCellDist(static_cast<long int>(wy), cy, ny) <=
                    visitedShell;
                for (long int ix = range.lo[0]; ix <= range.hi[0] && !pruned;
                     ++ix) {
                  const size_t wx = wrapCellIndex(ix, grid.nCells[0]);
                  if (yzInPrev &&
                      periodicCellDist(static_cast<long int>(wx), cx, nx) <=
                        visitedShell) {
                    continue;
                  }
                  const double gx = minCellGap(wx, 0);
                  const double gapLbSq =
                    grid.isOrthogonal ? (gzy2 + gx * gx) : (gx * gx);
                  if (gapLbSq >= minDistSq) {
                    continue;
                  }
                  scanCell(grid.flatIndex(wx, wy, wz));
                }
              }
            }
          }
        }

        if (!pruned && minDistSq > localBestDistSq) {
          localBestDistSq = minDistSq;
          localBestIdx = j;
        }
      }
#ifdef OPENMP_FOUND
#pragma omp critical(mcBlueNoiseBest)
#endif
      {
        if (localBestDistSq > bestDistSq ||
            (localBestDistSq == bestDistSq && localBestIdx < bestIdx)) {
          bestDistSq = localBestDistSq;
          bestIdx = localBestIdx;
        }
      }
    }
    const Eigen::Vector3d bestCandidate = candidates[bestIdx];
    coordinates.segment<3>(3 * i) = bestCandidate;
    if (gridActive) {
      const size_t c = cellIndexOf(bestCandidate);
      nextSample[static_cast<size_t>(i)] = cellHead[c];
      cellHead[c] = static_cast<int>(i);
    }
  }

  return coordinates;
}

long int
MCUniverseGenerator::findAppropriateLink(const size_t from,
                                         const double desiredR02,
                                         const double maxDistance)
{
  RUNTIME_EXP_IFN(this->simplifiedUniverse.xlinkTypes.size() ==
                    this->remainingCrossLinkerFunctionality.size(),
                  "Invalid internal state, number of and remaining "
                  "crosslink functionalities mismatch");

  const double normalisationFactorInExponential = -3. / (2. * desiredR02);

  std::vector<size_t> suitableMatches;
  std::vector<double> matchLogWeights;
  if (maxDistance < 0.) {
    matchLogWeights.reserve(
      static_cast<size_t>(this->nrOfAvailableCrosslinkSites));
    suitableMatches.reserve(
      static_cast<size_t>(this->nrOfAvailableCrosslinkSites));
    const size_t nCrosslinks = this->simplifiedUniverse.xlinkTypes.size();
    for (size_t i = 0; i < nCrosslinks; ++i) {
      const double logWeight = this->evaluatePartnerLogWeight(
        from, i, normalisationFactorInExponential, maxDistance);
      if (!std::isfinite(logWeight)) {
        continue;
      }
      suitableMatches.push_back(i);
      matchLogWeights.push_back(logWeight);
    }
  } else {
    // else: use a neighbour list instead, to improve performance
    if (!this->xlinkNeighbourList.isInitialized()) {
      this->resetNeighbourList();
    }
    // the bucket bounds assume that loop weights can only reduce a weight
    if (this->primaryLoopProbability <= 1. &&
        this->secondaryLoopProbability <= 1.) {
      const long int partner = this->samplePartnerFromBuckets(
        from, normalisationFactorInExponential, maxDistance);
      if (partner >= 0) {
        return partner;
      }
    }
    // rarely accepted or no partner at all: evaluate all candidates
    Eigen::ArrayXi acceptableIndices =
      this->xlinkNeighbourList.getIndicesCloseToCoordinates(
        this->getCrosslinkPosition(from), maxDistance);
    suitableMatches.reserve(static_cast<size_t>(acceptableIndices.size()));
    matchLogWeights.reserve(static_cast<size_t>(acceptableIndices.size()));
    for (Eigen::Index i = 0; i < acceptableIndices.size(); ++i) {
      const size_t crosslinkIdx = static_cast<size_t>(acceptableIndices(i));
      const double logWeight = this->evaluatePartnerLogWeight(
        from, crosslinkIdx, normalisationFactorInExponential, maxDistance);
      if (!std::isfinite(logWeight)) {
        continue;
      }
      suitableMatches.push_back(crosslinkIdx);
      matchLogWeights.push_back(logWeight);
    }
  }

  if (suitableMatches.empty()) {
    if (maxDistance > 0.) {
      std::cerr << "WARNING: No suitable partner found within max distance. "
                   "Increasing for this link."
                << std::endl;
      return this->findAppropriateLink(from, desiredR02, -1.);
    }
    return -1;
  }

  return static_cast<long int>(
    suitableMatches[sampleFromLogWeights(matchLogWeights, this->rng)]);
}

long int
MCUniverseGenerator::samplePartnerFromBuckets(
  const size_t from,
  const double normalisationFactorInExponential,
  const double maxDistance)
{
  // any number gives the same distribution; more are slower than evaluating
  // all candidates if acceptance is very unlikely
  constexpr int maxNrOfTrials = 64;

  if (this->freeSitesPerBucket.empty()) {
    this->freeSitesPerBucket = this->computeFreeSitesPerBucket();
  }

  this->xlinkNeighbourList.getBucketsWithMinDistances(
    this->getCrosslinkPosition(from), maxDistance, this->nearbyBuckets);
  this->cumulativeBucketWeights.clear();
  double totalWeight = 0.;
  for (const auto& [bucket, minDistanceSq] : this->nearbyBuckets) {
    const long int nrFree = this->freeSitesPerBucket[bucket];
    if (nrFree > 0) {
      totalWeight += static_cast<double>(nrFree) *
                     std::exp(minDistanceSq * normalisationFactorInExponential);
    }
    this->cumulativeBucketWeights.push_back(totalWeight);
  }
  if (!(totalWeight > 0.)) {
    return -1;
  }

  std::uniform_real_distribution<double> unitDistribution(0., 1.);
  for (int trial = 0; trial < maxNrOfTrials; ++trial) {
    // the first cumulative weight above the drawn one, hence never a bucket
    // without weight
    const auto chosen =
      std::upper_bound(this->cumulativeBucketWeights.begin(),
                       this->cumulativeBucketWeights.end(),
                       unitDistribution(this->rng) * totalWeight);
    if (chosen == this->cumulativeBucketWeights.end()) {
      continue;
    }
    const auto& [bucket, minDistanceSq] =
      this->nearbyBuckets[static_cast<size_t>(
        chosen - this->cumulativeBucketWeights.begin())];
    // all free sites of the bucket are equally likely
    long int site = std::uniform_int_distribution<long int>(
      0, this->freeSitesPerBucket[bucket] - 1)(this->rng);
    long int partner = -1;
    for (const int crosslinkIdx :
         this->xlinkNeighbourList.getBucketContents(bucket)) {
      site -= this->remainingCrossLinkerFunctionality[static_cast<size_t>(
        crosslinkIdx)];
      if (site < 0) {
        partner = crosslinkIdx;
        break;
      }
    }
    RUNTIME_EXP_IFN(partner >= 0, "Free sites per bucket are outdated.");

    const size_t partnerIdx = static_cast<size_t>(partner);
    const double weight = this->evaluatePartnerProbability(
      from, partnerIdx, normalisationFactorInExponential, maxDistance);
    const double bound =
      static_cast<double>(this->remainingCrossLinkerFunctionality[partnerIdx]) *
      std::exp(minDistanceSq * normalisationFactorInExponential);
    if (weight > 0. && unitDistribution(this->rng) * bound < weight) {
      return partner;
    }
  }
  return -1;
}

Eigen::Vector3d
MCUniverseGenerator::getCrosslinkPosition(const size_t crosslinkIdx) const
{
  return Eigen::Vector3d(this->simplifiedUniverse.xlinkX[crosslinkIdx],
                         this->simplifiedUniverse.xlinkY[crosslinkIdx],
                         this->simplifiedUniverse.xlinkZ[crosslinkIdx]);
}

std::vector<long int>
MCUniverseGenerator::computeFreeSitesPerBucket() const
{
  std::vector<long int> result(this->xlinkNeighbourList.getTotalNrOfBuckets(),
                               0);
  for (size_t bucket = 0; bucket < result.size(); ++bucket) {
    for (const int crosslinkIdx :
         this->xlinkNeighbourList.getBucketContents(bucket)) {
      result[bucket] +=
        this->remainingCrossLinkerFunctionality[static_cast<size_t>(
          crosslinkIdx)];
    }
  }
  return result;
}

void
MCUniverseGenerator::changeFreeSites(const size_t crosslinkIdx, const int delta)
{
  this->remainingCrossLinkerFunctionality[crosslinkIdx] += delta;
  this->nrOfAvailableCrosslinkSites += delta;
  if (!this->freeSitesPerBucket.empty()) {
    this->freeSitesPerBucket[this->xlinkNeighbourList.getBucketForCoordinates(
      this->getCrosslinkPosition(crosslinkIdx))] += delta;
  }
}

double
MCUniverseGenerator::evaluatePartnerProbability(
  const size_t from,
  const size_t to,
  const double normalisationFactorInExponential,
  const double maxDistance) const
{
  const double logWeight = this->evaluatePartnerLogWeight(
    from, to, normalisationFactorInExponential, maxDistance);
  if (!std::isfinite(logWeight)) {
    return -1.;
  }
  return std::exp(logWeight);
}

double
MCUniverseGenerator::evaluatePartnerLogWeight(
  const size_t from,
  const size_t to,
  const double normalisationFactorInExponential,
  const double maxDistance) const
{
  if (this->remainingCrossLinkerFunctionality[to] < 1) {
    return -std::numeric_limits<double>::infinity();
  }
  return std::log(
           static_cast<double>(this->remainingCrossLinkerFunctionality[to])) +
         this->computeLinkLogWeight(
           from, to, normalisationFactorInExponential, maxDistance);
}

double
MCUniverseGenerator::computeLinkLogWeight(
  const size_t from,
  const size_t to,
  const double normalisationFactorInExponential,
  const double maxDistance) const
{
  const double distSq = this->getVectorBetween(from, to).squaredNorm();
  if (maxDistance >= 0. && distSq >= maxDistance * maxDistance) {
    return -std::numeric_limits<double>::infinity();
  }
  const double loopFactor = this->computeLoopFactor(from, to);
  if (loopFactor <= 0.) {
    return -std::numeric_limits<double>::infinity();
  }
  return distSq * normalisationFactorInExponential + std::log(loopFactor);
}

void
MCUniverseGenerator::warnIfBoxTooSmallForMaxRms(const double maxRms)
{
  // linking strand by strand would repeat the warning for each of them
  if (maxRms <= this->largestRmsWarnedAbout) {
    return;
  }
  const double minThickness = this->box.getMinPerpendicularThickness();
  if (minThickness < 3.0 * maxRms) {
    this->largestRmsWarnedAbout = maxRms;
    std::cerr << "WARNING: Simulation box minimum thickness (" << minThickness
              << ") is small relative to ideal RMS strand end-to-end size ("
              << maxRms
              << "); minimum-image linking will compress strand "
                 "conformations. Use a box thickness >= 3 * R_rms to avoid "
                 "finite-size compression."
              << std::endl;
  }
}

void
MCUniverseGenerator::warnIfBoxTooSmallForStrands(
  const std::vector<size_t>& strandIndices,
  const double cInfinity)
{
  double maxRmsSq = 0.0;
  for (const size_t strandIdx : strandIndices) {
    if (strandIdx >= this->simplifiedUniverse.beadsInStrand.size()) {
      continue;
    }
    const int nBeads = this->simplifiedUniverse.beadsInStrand[strandIdx];
    if (nBeads <= 0) {
      continue;
    }
    const double b2 =
      this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx];
    const double rmsSq = cInfinity * static_cast<double>(nBeads + 1) * b2;
    if (rmsSq > maxRmsSq) {
      maxRmsSq = rmsSq;
    }
  }
  this->warnIfBoxTooSmallForMaxRms(std::sqrt(maxRmsSq));
}

void
MCUniverseGenerator::warnIfBoxTooSmallForStrandPairs(
  const std::vector<size_t>& strandIndices,
  const double cInfinity,
  const std::optional<size_t> fixedStrandIdx)
{
  const size_t nStrands = this->simplifiedUniverse.beadsInStrand.size();
  if (fixedStrandIdx.has_value()) {
    const size_t fixedIdx = *fixedStrandIdx;
    if (fixedIdx >= nStrands) {
      return;
    }
    const int fixedBeads = this->simplifiedUniverse.beadsInStrand[fixedIdx];
    const double fixedB2 =
      this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[fixedIdx];
    double maxRmsSq = 0.0;
    for (const size_t otherIdx : strandIndices) {
      if (otherIdx == fixedIdx || otherIdx >= nStrands) {
        continue;
      }
      const int otherBeads = this->simplifiedUniverse.beadsInStrand[otherIdx];
      if (fixedBeads <= 0 && otherBeads <= 0) {
        continue;
      }
      const double rmsSq =
        cInfinity * static_cast<double>(fixedBeads + otherBeads + 1) * fixedB2;
      if (rmsSq > maxRmsSq) {
        maxRmsSq = rmsSq;
      }
    }
    this->warnIfBoxTooSmallForMaxRms(std::sqrt(maxRmsSq));
    return;
  }

  // Track the two largest distinct strands (by bead count) and largest b^2
  std::optional<size_t> bestStrand1;
  std::optional<size_t> bestStrand2;
  double maxB2 = 0.0;
  for (const size_t strandIdx : strandIndices) {
    if (strandIdx >= nStrands) {
      continue;
    }
    if ((bestStrand1.has_value() && *bestStrand1 == strandIdx) ||
        (bestStrand2.has_value() && *bestStrand2 == strandIdx)) {
      continue;
    }
    const int nBeads = this->simplifiedUniverse.beadsInStrand[strandIdx];
    const double b2 =
      this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx];
    if (b2 > maxB2) {
      maxB2 = b2;
    }
    if (!bestStrand1.has_value() ||
        nBeads > this->simplifiedUniverse.beadsInStrand[*bestStrand1]) {
      bestStrand2 = bestStrand1;
      bestStrand1 = strandIdx;
    } else if (!bestStrand2.has_value() ||
               nBeads > this->simplifiedUniverse.beadsInStrand[*bestStrand2]) {
      bestStrand2 = strandIdx;
    }
  }
  if (bestStrand1.has_value() && bestStrand2.has_value()) {
    const int beads1 = this->simplifiedUniverse.beadsInStrand[*bestStrand1];
    const int beads2 = this->simplifiedUniverse.beadsInStrand[*bestStrand2];
    if (beads1 > 0 || beads2 > 0) {
      const double maxRmsSq =
        cInfinity * static_cast<double>(beads1 + beads2 + 1) * maxB2;
      this->warnIfBoxTooSmallForMaxRms(std::sqrt(maxRmsSq));
    }
  }
}

double
MCUniverseGenerator::computeLoopFactor(const size_t from, const size_t to) const
{
  const std::vector<int>& chainIds = this->simplifiedUniverse.xlinkChainId;
  const int chain1 = chainIds[from];
  const int chain2 = chainIds[to];
  if (to == from || chain1 == chain2) {
    return this->primaryLoopProbability;
  }
  double factor = 1.;
  if (this->secondaryLoopProbability == 1.) {
    return factor;
  }
  // apply the weight for every already existing back-link between the two
  // chains; the crosslinks of one chain are stored next to each other
  for (size_t xlinkIdx =
         pylimer_tools::utils::first_occuring_index(chainIds, chain1, from);
       xlinkIdx < chainIds.size() && chainIds[xlinkIdx] == chain1;
       ++xlinkIdx) {
    const long int xlinkIdxSigned = static_cast<long int>(xlinkIdx);
    for (const long int strandIdx :
         this->simplifiedUniverse.strandsOfXlink[xlinkIdx]) {
      const size_t strand = static_cast<size_t>(strandIdx);
      const long int otherStrandEnd =
        this->simplifiedUniverse.strandFrom[strand] == xlinkIdxSigned
          ? this->simplifiedUniverse.strandTo[strand]
          : this->simplifiedUniverse.strandFrom[strand];
      if (otherStrandEnd >= 0 &&
          chainIds[static_cast<size_t>(otherStrandEnd)] == chain2) {
        factor *= this->secondaryLoopProbability;
      }
    }
  }
  return factor;
}

double
MCUniverseGenerator::getIdealCutoff(const double cInfinity) const
{
  const std::vector<int>& beads = this->simplifiedUniverse.beadsInStrand;
  if (beads.empty()) {
    return -1.;
  }
  // the mean rather than the largest strand: queries may exceed the cell
  // size, whereas one long strand would make the cells useless for all others
  return this->maxDistanceProvider->getMaxDistance(
    std::accumulate(beads.begin(), beads.end(), 0.) /
        static_cast<double>(beads.size()) +
      1.,
    cInfinity);
}

void
MCUniverseGenerator::resetNeighbourList(const double cInfinity)
{
  this->freeSitesPerBucket.clear();
  const double idealCutoff = this->getIdealCutoff(cInfinity);
  if (idealCutoff > 0.) {
    const Eigen::VectorXd newCoordinates = this->getCrosslinkCoordinates();
    // several cells per cutoff, to scan less volume outside the cutoff sphere
    this->xlinkNeighbourList.initialize(
      newCoordinates, this->box, idealCutoff, 3.);
  }
}

void
MCUniverseGenerator::ensureNeighbourList(const double cInfinity)
{
  const double idealCutoff = this->getIdealCutoff(cInfinity);
  if (idealCutoff > 0. &&
      (!this->xlinkNeighbourList.isInitialized() ||
       this->xlinkNeighbourList.getBox() != this->box ||
       !APPROX_EQUAL(
         this->xlinkNeighbourList.getCutoff(), idealCutoff, 1e-9))) {
    this->resetNeighbourList(cInfinity);
  }
}

void
MCUniverseGenerator::updateNeighbourListCoordinates()
{
  this->freeSitesPerBucket.clear();
  this->ensureNeighbourList(1.);
  if (this->xlinkNeighbourList.isInitialized()) {
    this->xlinkNeighbourList.resetCoordinates(this->getCrosslinkCoordinates());
  }
}

double
MCUniverseGenerator::distanceBetween(const size_t i, const size_t j) const
{
  return this->getDistance(this->simplifiedUniverse.xlinkX[i],
                           this->simplifiedUniverse.xlinkY[i],
                           this->simplifiedUniverse.xlinkZ[i],
                           this->simplifiedUniverse.xlinkX[j],
                           this->simplifiedUniverse.xlinkY[j],
                           this->simplifiedUniverse.xlinkZ[j]);
}

Eigen::Vector3d
MCUniverseGenerator::getVectorBetween(const size_t i, const size_t j) const
{
  Eigen::Vector3d diff;
  diff << (this->simplifiedUniverse.xlinkX[j] -
           this->simplifiedUniverse.xlinkX[i]),
    (this->simplifiedUniverse.xlinkY[j] - this->simplifiedUniverse.xlinkY[i]),
    (this->simplifiedUniverse.xlinkZ[j] - this->simplifiedUniverse.xlinkZ[i]);
  this->box.handlePBC(diff);
  return diff;
}

double
MCUniverseGenerator::getDistance(const double x1,
                                 const double y1,
                                 const double z1,
                                 const double x2,
                                 const double y2,
                                 const double z2) const
{
  Eigen::Vector3d diff;
  diff << x2 - x1, y2 - y1, z2 - z1;
  this->box.handlePBC(diff);
  return diff.norm();
}

Eigen::Vector3d
MCUniverseGenerator::sampleCoordinatesWithinNBeadDistance(const int nBeads)
{
  const double stddev = std::sqrt(static_cast<double>(nBeads + 1) *
                                  this->meanSquaredBeadDistance / 3.);
  std::normal_distribution<double> otherEndCoordinateDist =
    std::normal_distribution<double>(0., stddev);
  // sample the coordinates delta, return
  Eigen::Vector3d otherEndCoordinates;
  otherEndCoordinates << otherEndCoordinateDist(this->rng),
    otherEndCoordinateDist(this->rng), otherEndCoordinateDist(this->rng);
  return otherEndCoordinates;
}

Eigen::VectorXd
MCUniverseGenerator::getCrosslinkCoordinates() const
{
  const size_t nCrosslinks = this->simplifiedUniverse.xlinkTypes.size();
  Eigen::VectorXd coordinates =
    Eigen::VectorXd(static_cast<Eigen::Index>(3 * nCrosslinks));
  for (size_t i = 0; i < nCrosslinks; ++i) {
    const Eigen::Index iIdx = static_cast<Eigen::Index>(i);
    coordinates(3 * iIdx) = this->simplifiedUniverse.xlinkX[i];
    coordinates(3 * iIdx + 1) = this->simplifiedUniverse.xlinkY[i];
    coordinates(3 * iIdx + 2) = this->simplifiedUniverse.xlinkZ[i];
  }
  return coordinates;
}

void
MCUniverseGenerator::linkStrandTo(const size_t strandIdx,
                                  const size_t crosslinkIdx)
{
  return this->linkStrandToCrosslink(strandIdx, crosslinkIdx, false);
}

void
MCUniverseGenerator::addStarCrosslinkers(
  const int nrOfStars,
  const int functionality,
  const int beadsPerStrand,
  const int crosslinkerAtomType,
  const int strandAtomType,
  const PositionDistribution positionDistribution)
{
  INVALIDARG_EXP_IFN(nrOfStars > 0, "Number of stars must be positive");
  INVALIDARG_EXP_IFN(functionality > 1, "Functionality must be greater than 1");
  INVALIDARG_EXP_IFN(beadsPerStrand > 0, "Beads per strand must be positive");

  // Store the current number of crosslinkers & strands before adding new ones
  const size_t firstNewCrosslinkerIdx =
    this->remainingCrossLinkerFunctionality.size();
  const size_t firstNewStrandIdx = this->simplifiedUniverse.strandFrom.size();

  // Add the crosslinkers first
  this->addCrosslinkers(
    nrOfStars, functionality, crosslinkerAtomType, positionDistribution);

  // Add the strands
  this->addStrands(nrOfStars * functionality, beadsPerStrand, strandAtomType);

  // For each star crosslinker, link the strands
  for (int starIdx = 0; starIdx < nrOfStars; ++starIdx) {
    const size_t crosslinkerIdx =
      firstNewCrosslinkerIdx + static_cast<size_t>(starIdx);

    // Add the strands for this star
    for (int armIdx = 0; armIdx < functionality; ++armIdx) {
      const size_t strandIdx =
        firstNewStrandIdx +
        static_cast<size_t>(starIdx) * static_cast<size_t>(functionality) +
        static_cast<size_t>(armIdx);

      // Link the strand to the crosslinker using the normal validation logic
      this->linkStrandToCrosslink(strandIdx, crosslinkerIdx, false);
    }
  }

#ifndef NDEBUG
  this->validateInternalState();
#endif
}

std::vector<size_t>
MCUniverseGenerator::findFreeStrandEnds() const
{
  std::vector<size_t> freeEnds;

  for (size_t i = 0; i < this->simplifiedUniverse.strandFrom.size(); ++i) {
    // Check "to" end
    if (this->simplifiedUniverse.strandTo[i] == UNCONNECTED) {
      freeEnds.push_back(i);
    }

    // Check "from" end (always applies if the "to" end is unconnected)
    if (this->simplifiedUniverse.strandFrom[i] == UNCONNECTED) {
      freeEnds.push_back(i);
    }
  }

  return freeEnds;
}

long int
MCUniverseGenerator::getAnchorOfFreeStrand(const size_t strandIdx) const
{
  INVALIDINDEX_EXP_IFN(strandIdx < this->simplifiedUniverse.strandFrom.size(),
                       "Strand index " + std::to_string(strandIdx) +
                         " is out of range.");
  if (this->simplifiedUniverse.strandTo[strandIdx] == UNCONNECTED) {
    return this->simplifiedUniverse.strandFrom[strandIdx];
  }
  INVALIDARG_EXP_IFN(
    this->simplifiedUniverse.strandFrom[strandIdx] == UNCONNECTED,
    "Strand " + std::to_string(strandIdx) + " has no unconnected end.");
  return this->simplifiedUniverse.strandTo[strandIdx];
}

double
MCUniverseGenerator::computeStrandPairLogWeight(const size_t strandIdx1,
                                                const size_t strandIdx2,
                                                const double cInfinity) const
{
  const long int anchor1 = this->getAnchorOfFreeStrand(strandIdx1);
  const long int anchor2 = this->getAnchorOfFreeStrand(strandIdx2);
  const double meanSquaredBeadDistance1 =
    this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx1];
  INVALIDARG_EXP_IFN(
    APPROX_EQUAL(
      meanSquaredBeadDistance1,
      this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx2],
      1e-12),
    "Require both strands to have comparable mean squared bead distances.");

  // without a crosslink on one side, there is no constraint on the distance
  if (anchor1 < 0 || anchor2 < 0) {
    return 0.;
  }

  const int nrOfBonds = this->simplifiedUniverse.beadsInStrand[strandIdx1] +
                        this->simplifiedUniverse.beadsInStrand[strandIdx2] + 1;
  const double maxDistance =
    this->maxDistanceProvider->getMaxDistance(nrOfBonds, cInfinity);
  return this->computeLinkLogWeight(
    static_cast<size_t>(anchor1),
    static_cast<size_t>(anchor2),
    -3. / (2. * nrOfBonds * meanSquaredBeadDistance1 * cInfinity),
    maxDistance);
}

void
MCUniverseGenerator::mergeStrands(const size_t keptIdx, const size_t droppedIdx)
{
  CrosslinkerUniverse& cu = this->simplifiedUniverse;
  INVALIDARG_EXP_IFN(keptIdx != droppedIdx,
                     "Cannot combine strand with itself (strand index: " +
                       std::to_string(keptIdx) + ")");
  long int newFrom = this->getAnchorOfFreeStrand(keptIdx);
  const long int droppedAnchor = this->getAnchorOfFreeStrand(droppedIdx);
  long int newTo = droppedAnchor;

  // verify that we don't override some emerging properties
  INVALIDARG_EXP_IFN(
    APPROX_EQUAL(cu.meanSquaredBeadDistanceInStrand[keptIdx],
                 cu.meanSquaredBeadDistanceInStrand[droppedIdx],
                 1e-12),
    "Require both strands to have comparable mean squared bead distances.");
  INVALIDARG_EXP_IFN(cu.strandBeadType[keptIdx] ==
                       cu.strandBeadType[droppedIdx],
                     "Require both strands to have the same bead type.");

  // a crosslink, else a connectable end, goes first
  if ((newFrom < 0 && newTo >= 0) ||
      (newFrom == EMPTY_BACKGROUND && newTo == UNCONNECTED)) {
    std::swap(newFrom, newTo);
  }
  cu.strandFrom[keptIdx] = newFrom;
  cu.strandTo[keptIdx] = newTo;
  cu.beadsInStrand[keptIdx] += cu.beadsInStrand[droppedIdx];

  if (droppedAnchor >= 0) {
    std::vector<long int>& strandsOfXlink =
      cu.strandsOfXlink[static_cast<size_t>(droppedAnchor)];
    const auto it =
      std::ranges::find(strandsOfXlink, static_cast<long int>(droppedIdx));
    if (it != strandsOfXlink.end()) {
      *it = static_cast<long int>(keptIdx);
    }
  }
  cu.strandFrom[droppedIdx] = UNCONNECTED;
  cu.strandTo[droppedIdx] = UNCONNECTED;
}

long int
MCUniverseGenerator::linkStrandToStrand(
  const size_t strandIdx,
  const std::vector<size_t>& candidateStrands,
  const double cInfinity)
{
  validateCInfinity(cInfinity);
  this->warnIfBoxTooSmallForStrandPairs(candidateStrands, cInfinity, strandIdx);
  return this->linkStrandToStrandImpl(strandIdx, candidateStrands, cInfinity);
}

long int
MCUniverseGenerator::linkStrandToStrandImpl(
  const size_t strandIdx,
  const std::vector<size_t>& candidateStrands,
  const double cInfinity)
{
  std::vector<double> weights;
  weights.reserve(candidateStrands.size());
  std::vector<size_t> validCandidates;
  validCandidates.reserve(candidateStrands.size());

  for (const size_t otherEnd : candidateStrands) {
    if (otherEnd == strandIdx) {
      continue; // Skip self-linking
    }
    const double logWeight =
      this->computeStrandPairLogWeight(strandIdx, otherEnd, cInfinity);
    if (std::isfinite(logWeight)) {
      weights.push_back(logWeight);
      validCandidates.push_back(otherEnd);
    }
  }

  if (validCandidates.empty()) {
    return -1;
  }

  const size_t selectedOtherStrand =
    validCandidates[sampleFromLogWeights(weights, this->rng)];

  const size_t keptIdx = std::min(strandIdx, selectedOtherStrand);
  const size_t droppedIdx = std::max(strandIdx, selectedOtherStrand);
  this->mergeStrands(keptIdx, droppedIdx);
  this->removeStrand(droppedIdx);

  return static_cast<long int>(selectedOtherStrand);
}

void
MCUniverseGenerator::linkStrandsToStrandsToConversion(
  const double targetStrandConversion,
  const double cInfinity)
{
  INVALIDARG_EXP_IFN(targetStrandConversion >= 0.0 &&
                       targetStrandConversion <= 1.0,
                     "Target strand conversion must be between 0 and 1, got " +
                       std::to_string(targetStrandConversion) + ".");
  validateCInfinity(cInfinity);

  CrosslinkerUniverse& cu = this->simplifiedUniverse;
  const size_t nStrands = cu.strandFrom.size();
  const size_t nCrosslinks = cu.xlinkTypes.size();

  // one entry per free strand end; tokenStrand says which strand it is on
  std::vector<size_t> tokenStrand = this->findFreeStrandEnds();
  if (tokenStrand.empty()) {
    return;
  }
  this->warnIfBoxTooSmallForStrandPairs(tokenStrand, cInfinity);
  std::ranges::shuffle(tokenStrand, this->rng);
  const size_t nTokens = tokenStrand.size();
  const size_t nConnectableEnds =
    2 * nStrands - this->countStrandEnds(EMPTY_BACKGROUND);

  std::vector<std::vector<size_t>> tokensOfStrand(nStrands);
  // the free ends, by whether their strand is connected to a crosslink
  std::vector<size_t> anchored;
  std::vector<size_t> unanchored;
  std::vector<std::vector<size_t>> anchoredAtXlink(nCrosslinks);
  std::vector<size_t> poolPosition(nTokens, 0);
  std::vector<bool> isUsed(nTokens, false);
  int maxBeads = 0; // of the anchored strands

  const auto insertToken = [&](const size_t token) {
    const size_t strand = tokenStrand[token];
    const long int anchor = this->getAnchorOfFreeStrand(strand);
    std::vector<size_t>& pool = anchor >= 0 ? anchored : unanchored;
    poolPosition[token] = pool.size();
    pool.push_back(token);
    if (anchor >= 0) {
      anchoredAtXlink[static_cast<size_t>(anchor)].push_back(token);
      maxBeads = std::max(maxBeads, cu.beadsInStrand[strand]);
    }
  };
  // must be called before the connections of the token's strand change
  const auto eraseToken = [&](const size_t token) {
    const long int anchor = this->getAnchorOfFreeStrand(tokenStrand[token]);
    std::vector<size_t>& pool = anchor >= 0 ? anchored : unanchored;
    pool[poolPosition[token]] = pool.back();
    poolPosition[pool.back()] = poolPosition[token];
    pool.pop_back();
    if (anchor >= 0) {
      std::erase(anchoredAtXlink[static_cast<size_t>(anchor)], token);
    }
  };

  for (size_t token = 0; token < nTokens; ++token) {
    tokensOfStrand[tokenStrand[token]].push_back(token);
    insertToken(token);
  }

  // with a max distance, only nearby crosslinks have to be searched
  pylimer_tools::entities::EigenNeighbourList neighbourList;
  const double typicalCutoff = this->getIdealCutoff(cInfinity);
  if (typicalCutoff > 0. && nCrosslinks > 0) {
    neighbourList.initialize(
      this->getCrosslinkCoordinates(), this->box, typicalCutoff, 3.);
  }
  Eigen::ArrayXi nearbyXlinks;

  std::vector<size_t> candidates;
  std::vector<double> weights;
  std::vector<bool> isDropped(nStrands, false);
  size_t nFreeEnds = nTokens;
  const auto currentConversion = [&]() {
    return static_cast<double>(nConnectableEnds - nFreeEnds) /
           static_cast<double>(nConnectableEnds);
  };

  try {
    for (size_t token = 0; token < nTokens && nFreeEnds >= 2 &&
                           currentConversion() < targetStrandConversion;
         ++token) {
      if (isUsed[token]) {
        continue;
      }
      const size_t strand = tokenStrand[token];
      // a strand does not link to itself
      for (const size_t own : tokensOfStrand[strand]) {
        eraseToken(own);
      }
      const long int anchor = this->getAnchorOfFreeStrand(strand);
      std::optional<size_t> partner;

      if (anchor < 0) {
        // all other free ends are equally likely
        const size_t nOthers = anchored.size() + unanchored.size();
        if (nOthers > 0) {
          const size_t chosen =
            std::uniform_int_distribution<size_t>(0, nOthers - 1)(this->rng);
          partner = chosen < anchored.size()
                      ? anchored[chosen]
                      : unanchored[chosen - anchored.size()];
        }
      } else {
        candidates.clear();
        weights.clear();
        const auto consider = [&](const size_t candidate) {
          const double logWeight = this->computeStrandPairLogWeight(
            strand, tokenStrand[candidate], cInfinity);
          if (std::isfinite(logWeight)) {
            candidates.push_back(candidate);
            weights.push_back(logWeight);
          }
        };
        const double cutoff = this->maxDistanceProvider->getMaxDistance(
          static_cast<double>(cu.beadsInStrand[strand] + maxBeads + 1),
          cInfinity);
        if (neighbourList.isInitialized() && cutoff > 0.) {
          const int nNearby = neighbourList.getIndicesCloseToCoordinates(
            nearbyXlinks,
            this->getCrosslinkPosition(static_cast<size_t>(anchor)),
            cutoff);
          for (int i = 0; i < nNearby; ++i) {
            for (const size_t candidate :
                 anchoredAtXlink[static_cast<size_t>(nearbyXlinks[i])]) {
              consider(candidate);
            }
          }
        } else {
          for (const size_t candidate : anchored) {
            consider(candidate);
          }
        }
        // the unconnected strands, each with weight 1, as one entry
        if (!unanchored.empty()) {
          weights.push_back(std::log(static_cast<double>(unanchored.size())));
        }
        if (!weights.empty()) {
          const size_t chosen = sampleFromLogWeights(weights, this->rng);
          partner = chosen < candidates.size()
                      ? candidates[chosen]
                      : unanchored[std::uniform_int_distribution<size_t>(
                          0, unanchored.size() - 1)(this->rng)];
        }
      }

      if (!partner.has_value()) {
        for (const size_t own : tokensOfStrand[strand]) {
          insertToken(own);
        }
        continue;
      }

      const size_t partnerStrand = tokenStrand[*partner];
      for (const size_t other : tokensOfStrand[partnerStrand]) {
        eraseToken(other);
      }
      const size_t keptIdx = std::min(strand, partnerStrand);
      const size_t droppedIdx = std::max(strand, partnerStrand);
      this->mergeStrands(keptIdx, droppedIdx);
      isDropped[droppedIdx] = true;
      isUsed[token] = true;
      isUsed[*partner] = true;
      nFreeEnds -= 2;

      // the other free ends of both strands are now on the merged one
      std::vector<size_t> remaining;
      for (const size_t merged : { strand, partnerStrand }) {
        for (const size_t other : tokensOfStrand[merged]) {
          if (!isUsed[other]) {
            remaining.push_back(other);
          }
        }
        tokensOfStrand[merged].clear();
      }
      for (const size_t other : remaining) {
        tokenStrand[other] = keptIdx;
        tokensOfStrand[keptIdx].push_back(other);
        insertToken(other);
      }
    }
  } catch (...) {
    this->removeStrands(isDropped);
    throw;
  }
  // remove the merged strands all at once
  this->removeStrands(isDropped);

  if (currentConversion() < targetStrandConversion) {
    std::cerr << "WARNING: Could not reach the strand conversion of "
              << targetStrandConversion << ", only " << currentConversion()
              << ", with " << nFreeEnds << " free ends remaining." << std::endl;
  }

  this->validateInternalState();
}
}
