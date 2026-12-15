#include "MCUniverseGenerator.h"

#include "BoolUtils.h"
#include "ParallelExceptionGuard.h"
#include <numbers>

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
MCUniverseGenerator::useZScoreMaxDistance(double newStdMultiplier,
                                          double innerMultiplier)
{
  this->configMaxDistanceProvider(std::make_unique<ZScoreMaxDistanceProvider>(
    newStdMultiplier, innerMultiplier));
}

void
MCUniverseGenerator::configMaxDistanceProvider(
  std::unique_ptr<MaxDistanceProvider> newMaxDistanceProvider)
{
  this->maxDistanceProvider = std::move(newMaxDistanceProvider);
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
  const std::vector<int> zeros(nrOfAtoms, 0);
  std::vector<double> xs;
  xs.reserve(nrOfAtoms);
  std::vector<double> ys;
  ys.reserve(nrOfAtoms);
  std::vector<double> zs;
  zs.reserve(nrOfAtoms);
  std::vector<pylimer_tools::entities::AtomId> ids;
  ids.reserve(nrOfAtoms);
  std::vector<int> types;
  types.reserve(nrOfAtoms);

  std::vector<pylimer_tools::entities::AtomId> bondsFrom = {};
  std::vector<pylimer_tools::entities::AtomId> bondsTo = {};

  // Add the crosslinkers
  pylimer_tools::entities::AtomId currentId = 1;
  for (size_t i = 0; i < nCrosslinks; ++i) {
    ids.push_back(currentId);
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
  ids.resize(nTotalAtoms);
  types.resize(nTotalAtoms);
  xs.resize(nTotalAtoms);
  ys.resize(nTotalAtoms);
  zs.resize(nTotalAtoms);
  for (size_t i = nCrosslinks; i < nTotalAtoms; ++i) {
    ids[i] = static_cast<pylimer_tools::entities::AtomId>(i + 1);
  }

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
      const Eigen::VectorXd coordinates = pylimer_tools::topo::
        entanglement_detection::sampleStrandBeadsOnDemand(
          this->box,
          this->simplifiedUniverse,
          strandI,
          this->simplifiedUniverse.strandSeeds[strandI],
          static_cast<int>(this->nMcSteps));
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

  universe.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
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
MCUniverseGenerator::addCrosslinkers(const int nrOfCrosslinkers,
                                     const int crosslinkerFunctionality,
                                     const int crossLinkerAtomType,
                                     const bool whiteNoise)
{
  const Eigen::VectorXd randomPos =
    this->generateRandomPositions(nrOfCrosslinkers, whiteNoise);

  this->addCrosslinkersAt(
    randomPos, crosslinkerFunctionality, crossLinkerAtomType);
}

void
MCUniverseGenerator::addRandomlyFunctionalizedStrands(
  const int nrOfStrands,
  std::vector<int> beadsPerStrand,
  double functionalizationProbability,
  const int crosslinkerFunctionality,
  const int crosslinkerAtomType,
  const int strandAtomType,
  const bool whiteNoise)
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
                                     whiteNoise);
}

void
MCUniverseGenerator::addFunctionalizedStrandsImpl(
  const int nrOfStrands,
  const std::vector<int>& beadsPerStrand,
  std::function<std::pair<bool, int>(int, int, int)> crosslinkSelector,
  const int defaultCrosslinkFunctionality,
  const int crosslinkerAtomType,
  const int strandAtomType,
  const bool whiteNoise)
{
#ifndef NDEBUG
  this->validateInternalState();
#endif

  const size_t nCrosslinksBefore =
    this->remainingCrossLinkerFunctionality.size();
  const size_t nStrandsBefore = this->simplifiedUniverse.strandFrom.size();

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

        strandIdOfCrosslink.push_back(
          static_cast<int>(nCrosslinksBefore + strandI));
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
                        whiteNoise);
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
  std::vector<int> beadsPerStrand,
  const int spacingBetweenCrosslinks,
  const int offsetToFirstCrosslink,
  const int crosslinkerFunctionality,
  const int crosslinkerAtomType,
  const int strandAtomType,
  const bool whiteNoise)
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
                                     whiteNoise);
}

void
MCUniverseGenerator::addCrosslinkStrands(const int nrOfCrosslinkStrands,
                                         std::vector<int> beadsPerStrand,
                                         const int crosslinkerFunctionality,
                                         const int crosslinkerAtomType,
                                         const int strandAtomType,
                                         const bool whiteNoise)
{
  INVALIDARG_EXP_IFN(nrOfCrosslinkStrands > 0, "");
  INVALIDARG_EXP_IFN(crosslinkerFunctionality >= 2,
                     "Crosslinker functionality must be at least 2. Use "
                     "solvent chains instead for lower functionalities.");
  INVALIDARG_EXP_IFN(nrOfCrosslinkStrands >= 0 &&
                       static_cast<size_t>(nrOfCrosslinkStrands) ==
                         beadsPerStrand.size(),
                     "Inconsistent sizes");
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
                        whiteNoise);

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
    this->simplifiedUniverse.xlinkChainId[to] = static_cast<int>(from);
  }

  this->updateNeighbourListCoordinates();
  this->validateInternalState();
}

void
MCUniverseGenerator::addSolventChains(const int nrOfSolventChains,
                                      const int chainLength,
                                      const int solventAtomType,
                                      bool whiteNoise)
{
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
MCUniverseGenerator::addMonofunctionalStrands(const int nrOfStrands,
                                              std::vector<int> beadsPerChains,
                                              const int strandAtomType)
{
  INVALIDARG_EXP_IFN(nrOfStrands >= 0 && beadsPerChains.size() ==
                                           static_cast<size_t>(nrOfStrands),
                     "Nr of strands (" + std::to_string(nrOfStrands) +
                       ") must be equal to the number "
                       "of chainLengths (" +
                       std::to_string(beadsPerChains.size()) + ") provided.");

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
                                const std::vector<int> beadsPerChains,
                                const int strandAtomType)
{
  INVALIDARG_EXP_IFN(
    nrOfStrands >= 0 &&
      beadsPerChains.size() == static_cast<size_t>(nrOfStrands),
    "Inconsistent nr of strands and nr of beads per strand given.");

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
      this->maxDistanceProvider->getMaxDistance(static_cast<double>(
        this->simplifiedUniverse.beadsInStrand[strandIdx] + 1)));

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
#ifndef NDEBUG
  this->validateInternalState();
#endif

  // prepare sampling of partners
  const size_t nCrosslinks = this->simplifiedUniverse.xlinkTypes.size();

  const size_t nrOfStrands = this->simplifiedUniverse.strandFrom.size();
  std::vector<size_t> availableStrandEnds;
  availableStrandEnds.reserve(2 * nrOfStrands);
  for (size_t i = 0; i < nrOfStrands; ++i) {
    // each strand is available with two ends, assuming they are unconnected
    if (this->simplifiedUniverse.strandFrom[i] == UNCONNECTED) {
      availableStrandEnds.push_back(i);
    }
    if (this->simplifiedUniverse.strandTo[i] == UNCONNECTED) {
      availableStrandEnds.push_back(i);
    }
  }
  availableStrandEnds.shrink_to_fit();
  std::ranges::shuffle(availableStrandEnds, this->rng);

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

  // sites taken from the list, and whether they were accepted, for backtracking
  std::stack<std::pair<size_t, bool>> removedCrosslinkSites;

  // link one strand at a time until we reach the target conversion
  const size_t maxStep =
    std::min(availableStrandEnds.size(), availableCrosslinkSites.size());
  for (size_t sampleIdx = 0; sampleIdx < maxStep; ++sampleIdx) {
    const BackTrackStatus status = linkingController(
      *this, static_cast<long int>(maxStep) - static_cast<long int>(sampleIdx));
    if (status == BackTrackStatus::STOP) {
      break;
    } else if (status == BackTrackStatus::TRACK_FORWARD) {
      const size_t strandIdx = availableStrandEnds[sampleIdx];
      const double timesNForR02 =
        this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx] *
        cInfinity;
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
          static_cast<double>(
            this->simplifiedUniverse.beadsInStrand[strandIdx] + 1) *
            timesNForR02,
          this->maxDistanceProvider->getMaxDistance(
            this->simplifiedUniverse.beadsInStrand[strandIdx] + 1));

        // it should be thought through again what to do in this case, where
        // there is no matching crosslink.
        // RUNTIME_EXP_IFN(partnerCrosslinker >= 0, "No suitable crosslink
        // partner found.");
        if (partnerCrosslinker < 0) {
          continue;
        }

        const size_t partnerIdx = static_cast<size_t>(partnerCrosslinker);
        this->simplifiedUniverse.strandTo[strandIdx] = partnerCrosslinker;
        this->changeFreeSites(partnerIdx, -1);
        this->simplifiedUniverse.strandsOfXlink[partnerIdx].push_back(
          static_cast<long int>(strandIdx));
      } else {
        // otherwise, randomly choose a free crosslink site: accepting a listed
        // site with probability "free sites / listed sites" of its
        // cross-linker makes all free sites equally likely
        size_t crosslinkIdxIdx = 0;
        bool found = false;
        while (!found && !availableCrosslinkSites.empty()) {
          crosslinkIdxIdx = availableCrosslinkSites.back();
          availableCrosslinkSites.pop_back();
          const long int nrFree =
            this->remainingCrossLinkerFunctionality[crosslinkIdxIdx];
          const long int nrListed = nrOfListedSites[crosslinkIdxIdx];
          found = nrFree >= nrListed || acceptanceDistribution(this->rng) *
                                            static_cast<double>(nrListed) <
                                          static_cast<double>(nrFree);
          nrOfListedSites[crosslinkIdxIdx] -= 1;
          removedCrosslinkSites.emplace(crosslinkIdxIdx, found);
        }

        if (!found) {
          std::cerr << "No more crosslink sites available." << std::endl;
          break;
        }

        // link to this crosslink
        this->simplifiedUniverse.strandFrom[strandIdx] =
          static_cast<long int>(crosslinkIdxIdx);
        this->changeFreeSites(crosslinkIdxIdx, -1);
        this->simplifiedUniverse.strandsOfXlink[crosslinkIdxIdx].push_back(
          static_cast<long int>(strandIdx));
      }
    } else {
      assert(status == BackTrackStatus::TRACK_BACKWARD);
      // track backward -> reset the last link done
      sampleIdx -= 1;
      const size_t strandIdx = availableStrandEnds[sampleIdx];
      // this strand has been assigned a partner last step, add it again
      long int linkedXlink = -1;
      if (this->simplifiedUniverse.strandTo[strandIdx] >= 0) {
        linkedXlink = this->simplifiedUniverse.strandTo[strandIdx];
        this->simplifiedUniverse.strandTo[strandIdx] = UNCONNECTED;
      } else {
        linkedXlink = this->simplifiedUniverse.strandFrom[strandIdx];
        this->simplifiedUniverse.strandFrom[strandIdx] = UNCONNECTED;
        // need to re-fill the available crosslink sites for the
        // first strand end: the accepted one, and the ones rejected before it
        const auto relist = [&]() {
          const size_t site = removedCrosslinkSites.top().first;
          removedCrosslinkSites.pop();
          availableCrosslinkSites.push_back(site);
          nrOfListedSites[site] += 1;
          return site;
        };
        while (relist() != static_cast<size_t>(linkedXlink)) {
        }
        while (!removedCrosslinkSites.empty() &&
               !removedCrosslinkSites.top().second) {
          relist();
        }
      }

      const size_t linkedXlinkIdx = static_cast<size_t>(linkedXlink);
      this->changeFreeSites(linkedXlinkIdx, 1);
      this->simplifiedUniverse.strandsOfXlink[linkedXlinkIdx].pop_back();

      // one step back more, since the iteration will iterate anyway
      sampleIdx -= 1;
    }
  }

  this->validateInternalState();
}

void
MCUniverseGenerator::linkStrandsToConversion(
  const double targetCrossLinkerConversion,
  const double cInfinity)
{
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

  long int potentialNewBonds = 0;
  for (size_t i = 0; i < this->simplifiedUniverse.strandFrom.size(); ++i) {
    if (this->simplifiedUniverse.strandFrom[i] == UNCONNECTED) {
      potentialNewBonds += 1;
    }
    if (this->simplifiedUniverse.strandTo[i] == UNCONNECTED) {
      potentialNewBonds += 1;
    }
  }
  if (currentCrosslinkerConversion +
        static_cast<double>(potentialNewBonds) * conversionPerBond <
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
}

void
MCUniverseGenerator::linkStrandsToSolubleFraction(double targetSolubleFraction,
                                                  const double cInfinity)
{
  INVALIDARG_EXP_IFN(APPROX_WITHIN(targetSolubleFraction, 0., 1., 1e-8),
                     "Soluble fraction must be between 0 and 1, got " +
                       std::to_string(targetSolubleFraction) + ".");

  BackTrackStatus status = BackTrackStatus::TRACK_FORWARD;
  long int nSteps = 0;
  long int lastStep = 0;
  long int currentStep = 0;

  this->linkStrandsCallback(
    [targetSolubleFraction, &status, &nSteps, &lastStep, &currentStep](
      const MCUniverseGenerator& gen, const long int nStrandsRemaining) {
      if (currentStep == 0) {
        // go all in, we want to jump to end to know when to stop
        nSteps = nStrandsRemaining;
      }
      currentStep += 1;
      nSteps = std::max<long int>(nSteps, 1L);
      // make large step without force relaxation
      if ((currentStep < lastStep + nSteps) &&
          // but only if the last strand will not be reached with this large
          // step
          (nStrandsRemaining > 2)) {
        return status;
      }

      lastStep = currentStep;
      // actually start force relaxation
      pylimer_tools::sim::mehp::MEHPSimulator forceBalance =
        gen.getMEHPSimulator({},
                             pylimer_tools::sim::mehp::EntanglementMode::NONE);
      (void)forceBalance.run();

      // finally, calculate the soluble fraction
      const double solubleFraction = forceBalance.getSolubleWeightFraction();
      std::cout << "Got w_sol = " << solubleFraction << " at step "
                << currentStep << " (+" << nSteps << ") with "
                << nStrandsRemaining << " strands remaining." << std::endl;
      if (solubleFraction > targetSolubleFraction) {
        nSteps /= 2;
        status = BackTrackStatus::TRACK_FORWARD;
        return status;
      } else if (APPROX_EQUAL(solubleFraction, targetSolubleFraction, 1e-12)) {
        return BackTrackStatus::STOP;
      } else {
        if (nSteps == 1) {
          return BackTrackStatus::STOP;
        }
        status = BackTrackStatus::TRACK_BACKWARD;
        nSteps /= 2;
        return BackTrackStatus::TRACK_BACKWARD;
      };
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
  const size_t nCrosslinks = this->simplifiedUniverse.xlinkTypes.size();
  const size_t nAtomsTotal = static_cast<size_t>(std::reduce(
                               this->simplifiedUniverse.beadsInStrand.begin(),
                               this->simplifiedUniverse.beadsInStrand.end(),
                               0)) +
                             nCrosslinks;

  // first, remove already the strands that we know will not be relevant
  std::vector<bool> isFreeStrand(this->simplifiedUniverse.strandFrom.size());
  for (size_t i = 0; i < isFreeStrand.size(); ++i) {
    isFreeStrand[i] = this->simplifiedUniverse.strandFrom[i] < 0 &&
                      this->simplifiedUniverse.strandTo[i] < 0;
  }
  this->removeStrands(isFreeStrand);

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
                    this->simplifiedUniverse.strandFrom.size(),
                  "Number of springs does not match the number of strands. "
                  "Therefore, the mapping would be incorrect.");

  // now that we know which springs and nodes are soluble,
  // we can remove them
  std::vector<bool> isSolubleStrand(static_cast<size_t>(activeSprings.size()));
  for (size_t i = 0; i < isSolubleStrand.size(); ++i) {
    isSolubleStrand[i] = !activeSprings[static_cast<Eigen::Index>(i)];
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
    const size_t newNrOfAtoms =
      static_cast<size_t>(
        std::reduce(this->simplifiedUniverse.beadsInStrand.begin(),
                    this->simplifiedUniverse.beadsInStrand.end(),
                    0)) +
      this->simplifiedUniverse.xlinkTypes.size();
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
    (seed.empty() && this->simplifiedUniverse.strandSeeds.size() !=
                       this->simplifiedUniverse.strandFrom.size())
      ? this->getCurrentSeed()
      : seed;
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
                                      static_cast<int>(this->nMcSteps));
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
  const bool filterDanglingAndSoluble,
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
                                              filterDanglingAndSoluble);
  return this->getMEHPSimulator(entanglements,
                                entanglementMode,
                                std::move(evaluator),
                                is2D,
                                crossLinkerType);
}

void
MCUniverseGenerator::relaxCrosslinks()
{
  pylimer_tools::sim::mehp::MEHPNetwork net = this->getMEHPNetwork(
    {}, pylimer_tools::sim::mehp::EntanglementMode::NONE, false, true);
  net.assumeBoxLargeEnough = true;
  pylimer_tools::sim::mehp::MEHPSimulator forceRelaxer(net);
  pylimer_tools::sim::mehp::MEHPNonlinearSolverConfig config;
  config.maxNrOfSteps = 250000;
  config.xtol = 1e-12;
  config.ftol = 1e-9;
  (void)forceRelaxer.run(config);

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
  const size_t nAtomsTotal = static_cast<size_t>(std::reduce(
                               this->simplifiedUniverse.beadsInStrand.begin(),
                               this->simplifiedUniverse.beadsInStrand.end(),
                               0)) +
                             this->simplifiedUniverse.xlinkTypes.size();
  return nAtomsTotal;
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
  return 1. - (static_cast<double>(this->nrOfAvailableCrosslinkSites) /
               static_cast<double>(this->originalNrOfAvailableCrosslinkSites));
}

double
MCUniverseGenerator::getCurrentStrandsConversion() const
{
  const size_t nStrands = this->simplifiedUniverse.strandFrom.size();
  const size_t nFreeEndsFrom = static_cast<size_t>(std::ranges::count_if(
    this->simplifiedUniverse.strandFrom,
    [](const long int from) { return from == UNCONNECTED; }));
  const size_t nFreeEndsTo = static_cast<size_t>(
    std::ranges::count_if(this->simplifiedUniverse.strandTo,
                          [](const long int to) { return to == UNCONNECTED; }));
  const size_t nFreeEnds = nFreeEndsFrom + nFreeEndsTo;
  return 1. - (static_cast<double>(nFreeEnds) /
               (static_cast<double>(nStrands) * 2.0));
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
    std::reduce(this->remainingCrossLinkerFunctionality.begin(),
                this->remainingCrossLinkerFunctionality.end(),
                0);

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
                                   Eigen::VectorXd coordinates)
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

  for (size_t i = 0; i < nToAdd; ++i) {
    const Eigen::Index iIdx = static_cast<Eigen::Index>(i);
    this->simplifiedUniverse.xlinkTypes.push_back(atomType);
    indicesAdded.push_back(currentNrOfJunctions + i);

    this->simplifiedUniverse.xlinkX.push_back(coordinates(3 * iIdx));
    this->simplifiedUniverse.xlinkY.push_back(coordinates(3 * iIdx + 1));
    this->simplifiedUniverse.xlinkZ.push_back(coordinates(3 * iIdx + 2));

    this->simplifiedUniverse.xlinkChainId.push_back(
      static_cast<int>(currentNrOfJunctions + i));
    this->simplifiedUniverse.strandsOfXlink.push_back({});
  }

  return indicesAdded;
}

std::vector<size_t>
MCUniverseGenerator::addXlinkAtoms(const int nrOfAtomsToAdd,
                                   const int atomType,
                                   const bool whiteNoise)
{
  const Eigen::VectorXd randomPos =
    this->generateRandomPositions(nrOfAtomsToAdd, whiteNoise);
  return this->addXlinkAtoms(nrOfAtomsToAdd, atomType, randomPos);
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
  Eigen::VectorXd coordinates = Eigen::VectorXd::Zero(3 * nSamples);
  const bool useBoxFractional =
    !this->box.isOrthogonal() || !this->box.getOrigin().isZero();
  std::uniform_real_distribution<double> unitDist(0.0, 1.0);

  auto drawSample = [&]() -> Eigen::Vector3d {
    if (useBoxFractional) {
      return this->box.fromFractional(Eigen::Vector3d(
        unitDist(this->rng), unitDist(this->rng), unitDist(this->rng)));
    }
    return Eigen::Vector3d(
      this->distX(this->rng), this->distY(this->rng), this->distZ(this->rng));
  };

  // blue noise
  // inspiration:
  // https://github.com/Atrix256/RandomCode/blob/master/Mitchell/Source.cpp
  for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(nSamples); ++i) {
    if (i == 0) {
      coordinates.segment<3>(0) = drawSample();
      continue;
    }

    const size_t numCandidates =
      std::min<size_t>(static_cast<size_t>(i) + 1,
                       500); // decrease the multiplier to speed things up
    // draw all candidates upfront (serially, to keep the RNG stream unchanged)
    std::vector<Eigen::Vector3d> candidates(numCandidates);
    for (size_t j = 0; j < numCandidates; ++j) {
      candidates[j] = drawSample();
    }

    // Pick the candidate with the largest distance to its closest sample;
    // on ties, the first one. Evaluating a candidate stops as soon as it
    // cannot beat the best so far in its thread, which does not change the
    // result.
    double bestDistance = -1.0;
    size_t bestIdx = 0;
#ifdef OPENMP_FOUND
#pragma omp parallel if (numCandidates * static_cast<size_t>(i) >= 50000)
#endif
    {
      double localBestDistance = -1.0;
      size_t localBestIdx = 0;
#ifdef OPENMP_FOUND
#pragma omp for schedule(static) nowait
#endif
      for (size_t j = 0; j < numCandidates; ++j) {
        const Eigen::Vector3d& candidate = candidates[j];
        double minDistance = std::numeric_limits<double>::max();
        bool pruned = false;
        for (Eigen::Index k = 0; k < i; ++k) {
          const double dist = this->getDistance(candidate[0],
                                                candidate[1],
                                                candidate[2],
                                                coordinates(3 * k),
                                                coordinates(3 * k + 1),
                                                coordinates(3 * k + 2));
          if (dist <= localBestDistance) {
            pruned = true;
            break;
          }
          if (dist < minDistance) {
            minDistance = dist;
          }
        }
        if (!pruned && minDistance > localBestDistance) {
          localBestDistance = minDistance;
          localBestIdx = j;
        }
      }
#ifdef OPENMP_FOUND
#pragma omp critical(mcBlueNoiseBest)
#endif
      {
        if (localBestDistance > bestDistance ||
            (localBestDistance == bestDistance && localBestIdx < bestIdx)) {
          bestDistance = localBestDistance;
          bestIdx = localBestIdx;
        }
      }
    }
    const Eigen::Vector3d bestCandidate = candidates[bestIdx];

    coordinates.segment<3>(3 * i) = bestCandidate;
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
  std::vector<double> matchWeights;
  if (maxDistance < 0.) {
    matchWeights.reserve(
      static_cast<size_t>(this->nrOfAvailableCrosslinkSites));
    suitableMatches.reserve(
      static_cast<size_t>(this->nrOfAvailableCrosslinkSites));
    const size_t nCrosslinks = this->simplifiedUniverse.xlinkTypes.size();
    for (size_t i = 0; i < nCrosslinks; ++i) {
      double thisWeight = this->evaluatePartnerProbability(
        from, i, normalisationFactorInExponential, maxDistance);
      if (thisWeight <= 0.0) {
        continue;
      }
      suitableMatches.push_back(i);
      matchWeights.push_back(thisWeight);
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
    matchWeights.reserve(static_cast<size_t>(acceptableIndices.size()));
    for (Eigen::Index i = 0; i < acceptableIndices.size(); ++i) {
      const size_t crosslinkIdx = static_cast<size_t>(acceptableIndices(i));
      double thisWeight = this->evaluatePartnerProbability(
        from, crosslinkIdx, normalisationFactorInExponential, maxDistance);
      if (thisWeight <= 0.0) {
        continue;
      }
      suitableMatches.push_back(crosslinkIdx);
      matchWeights.push_back(thisWeight);
    }
  }

  if (suitableMatches.size() == 0) {
    if (maxDistance > 0.) {
      std::cerr << "No suitable partner found within max distance. "
                   "Increasing for this link."
                << std::endl;
      return this->findAppropriateLink(from, desiredR02, -1.);
    }
    return -1;
  }

  std::discrete_distribution<long int> weightDist(matchWeights.begin(),
                                                  matchWeights.end());
  return static_cast<long int>(
    suitableMatches[static_cast<size_t>(weightDist(this->rng))]);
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
  const double maxDistance,
  const bool respectXlinkChains)
{
  if (this->remainingCrossLinkerFunctionality[to] < 1) {
    return -1.;
  }
  const Eigen::Vector3d dist = this->getVectorBetween(from, to);
  double thisWeight = -1.;
  const double distSq = dist.squaredNorm();
  if (maxDistance < 0. || distSq < maxDistance * maxDistance) {
    thisWeight =
      static_cast<double>(this->remainingCrossLinkerFunctionality[to]) *
      std::exp(distSq * normalisationFactorInExponential);
    const int strand1 = this->simplifiedUniverse.xlinkChainId[from];
    const int strand2 = this->simplifiedUniverse.xlinkChainId[to];
    if (to == from || (respectXlinkChains && strand1 == strand2)) {
      thisWeight *= this->primaryLoopProbability;
    }
    if (this->secondaryLoopProbability != 1.) {
      // check whether this crosslink would lead to a secondary loop
      // => apply weight for every other already existing back-link

      // secondary loops in this case are any loops between two strands
      // we store the chain ids sequentially -> use to reduce the
      // iterations
      size_t xlinkIdxOnStrand1 =
        respectXlinkChains
          ? pylimer_tools::utils::first_occuring_index(
              this->simplifiedUniverse.xlinkChainId, strand1, from)
          : from;
      assert(xlinkIdxOnStrand1 < this->simplifiedUniverse.xlinkChainId.size());
      while (xlinkIdxOnStrand1 < this->simplifiedUniverse.xlinkChainId.size() &&
             this->simplifiedUniverse.xlinkChainId[xlinkIdxOnStrand1] ==
               strand1) {
        const long int xlinkIdxSigned =
          static_cast<long int>(xlinkIdxOnStrand1);
        for (const long int partnersSubStrandSigned :
             this->simplifiedUniverse.strandsOfXlink[xlinkIdxOnStrand1]) {
          const size_t partnersSubStrand =
            static_cast<size_t>(partnersSubStrandSigned);
          assert(this->simplifiedUniverse.strandFrom[partnersSubStrand] ==
                   xlinkIdxSigned ||
                 this->simplifiedUniverse.strandTo[partnersSubStrand] ==
                   xlinkIdxSigned);
          const long int otherStrandEnd =
            this->simplifiedUniverse.strandFrom[partnersSubStrand] ==
                xlinkIdxSigned
              ? this->simplifiedUniverse.strandTo[partnersSubStrand]
              : this->simplifiedUniverse.strandFrom[partnersSubStrand];
          bool wouldBeSecondaryLoop = false;
          if (otherStrandEnd >= 0) {
            // more complex logic to consider crosslink chains
            wouldBeSecondaryLoop = ((
              strand2 == this->simplifiedUniverse
                           .xlinkChainId[static_cast<size_t>(otherStrandEnd)]));
          }
          if (wouldBeSecondaryLoop) {
            thisWeight *= this->secondaryLoopProbability;
          }
        }
        xlinkIdxOnStrand1 += 1;
        if (!respectXlinkChains) {
          break;
        }
      }
    }
  }
  return thisWeight;
}

double
MCUniverseGenerator::getIdealCutoff() const
{
  if (this->simplifiedUniverse.beadsInStrand.size() == 0) {
    return -1.;
  }
  return this->maxDistanceProvider->getMaxDistance(
    static_cast<double>(
      *std::max_element(std::begin(this->simplifiedUniverse.beadsInStrand),
                        std::end(this->simplifiedUniverse.beadsInStrand))) +
    1.);
}

void
MCUniverseGenerator::resetNeighbourList()
{
  this->freeSitesPerBucket.clear();
  const double idealCutoff = this->getIdealCutoff();
  if (idealCutoff > 0.) {
    const Eigen::VectorXd newCoordinates = this->getCrosslinkCoordinates();
    // several cells per cutoff, to scan less volume outside the cutoff sphere
    this->xlinkNeighbourList.initialize(
      newCoordinates, this->box, idealCutoff, 3.);
  }
}

void
MCUniverseGenerator::updateNeighbourListCoordinates()
{
  this->freeSitesPerBucket.clear();
  const double idealCutoff = this->getIdealCutoff();
  if (idealCutoff > 0.) {
    if (!this->xlinkNeighbourList.isInitialized() ||
        this->xlinkNeighbourList.getBox() != this->box ||
        !APPROX_EQUAL(
          this->xlinkNeighbourList.getCutoff(), idealCutoff, 1e-9)) {
      this->resetNeighbourList();
    } else {
      const Eigen::VectorXd newCoordinates = this->getCrosslinkCoordinates();
      this->xlinkNeighbourList.resetCoordinates(newCoordinates);
    }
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
MCUniverseGenerator::addStarCrosslinkers(const int nrOfStars,
                                         const int functionality,
                                         const int beadsPerStrand,
                                         const int crosslinkerAtomType,
                                         const int strandAtomType,
                                         const bool whiteNoise)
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
    nrOfStars, functionality, crosslinkerAtomType, whiteNoise);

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

double
MCUniverseGenerator::calculateStrandCombinationProbability(
  const size_t strandIdx1,
  const size_t strandIdx2,
  const double cInfinity)
{
  INVALIDINDEX_EXP_IFN(
    strandIdx1 < this->simplifiedUniverse.strandFrom.size(),
    "Strand 1 index " + std::to_string(strandIdx1) +
      " is out of range (maximum allowed: " +
      std::to_string(this->simplifiedUniverse.strandFrom.size() - 1) + ")");
  INVALIDINDEX_EXP_IFN(
    strandIdx2 < this->simplifiedUniverse.strandFrom.size(),
    "Strand 2 index " + std::to_string(strandIdx2) +
      " is out of range (maximum allowed: " +
      std::to_string(this->simplifiedUniverse.strandFrom.size() - 1) + ")");
  INVALIDARG_EXP_IFN(this->simplifiedUniverse.strandTo[strandIdx1] ==
                       UNCONNECTED,
                     "Expect at least one end of strand 1 to be unconnected.");
  INVALIDARG_EXP_IFN(this->simplifiedUniverse.strandTo[strandIdx2] ==
                       UNCONNECTED,
                     "Expect at least one end of strand 2 to be unconnected.");
  INVALIDARG_EXP_IFN(
    APPROX_EQUAL(
      this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx1],
      this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx2],
      1e-12),
    "Require both strands to have comparable mean squared bead distances.");

  // For free strand ends, we don't know the exact end-to-end distance
  // We assume a distance of 0
  // since the positions are not constrained by existing connections

  // Check if both ends are truly free (both ends of both strands are
  // unconnected or free background)
  bool strand1FullyFree = (this->simplifiedUniverse.strandFrom[strandIdx1] < 0);
  bool strand2FullyFree = (this->simplifiedUniverse.strandFrom[strandIdx2] < 0);

  if (strand1FullyFree || strand2FullyFree) {
    return 1.0;
  }

  // If each one end of each strand is connected, we can estimate the distance
  // between the connected ends and use that for probability calculation
  long int connectedEnd1 = this->simplifiedUniverse.strandFrom[strandIdx1];
  long int connectedEnd2 = this->simplifiedUniverse.strandFrom[strandIdx2];

  assert(connectedEnd1 >= 0 && connectedEnd2 >= 0);

  // Calculate combined strand length
  int totalBeads = this->simplifiedUniverse.beadsInStrand[strandIdx1] +
                   this->simplifiedUniverse.beadsInStrand[strandIdx2];

  double desiredR02 =
    (totalBeads + 1.) *
    this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx1] *
    cInfinity;
  const double normalisationFactorInExponential = -3. / (2. * desiredR02);

  return this->evaluatePartnerProbability(
    static_cast<size_t>(connectedEnd1),
    static_cast<size_t>(connectedEnd2),
    normalisationFactorInExponential,
    this->maxDistanceProvider->getMaxDistance(totalBeads + 1));
}

void
MCUniverseGenerator::combineStrands(const size_t strandIdx1,
                                    const size_t strandIdx2)
{
  if (strandIdx2 < strandIdx1) {
    return this->combineStrands(strandIdx2, strandIdx1);
  }
  INVALIDARG_EXP_IFN(strandIdx1 != strandIdx2,
                     "Cannot combine strand with itself (strand index: " +
                       std::to_string(strandIdx1) + ")");
  INVALIDINDEX_EXP_IFN(
    strandIdx1 < this->simplifiedUniverse.strandFrom.size(),
    "Strand 1 index " + std::to_string(strandIdx1) +
      " is out of range (maximum allowed: " +
      std::to_string(this->simplifiedUniverse.strandFrom.size() - 1) + ")");
  INVALIDINDEX_EXP_IFN(
    strandIdx2 < this->simplifiedUniverse.strandFrom.size(),
    "Strand 2 index " + std::to_string(strandIdx2) +
      " is out of range (maximum allowed: " +
      std::to_string(this->simplifiedUniverse.strandFrom.size() - 1) + ")");
  assert(strandIdx1 < strandIdx2);

  // verify that we don't override some emerging properties
  INVALIDARG_EXP_IFN(
    APPROX_EQUAL(
      this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx1],
      this->simplifiedUniverse.meanSquaredBeadDistanceInStrand[strandIdx2],
      1e-12),
    "Require both strands to have comparable mean squared bead distances.");
  INVALIDARG_EXP_IFN(this->simplifiedUniverse.strandBeadType[strandIdx1] ==
                       this->simplifiedUniverse.strandBeadType[strandIdx2],
                     "Require both strands to have the same bead type.");

  // Verify the ends are actually free
  INVALIDARG_EXP_IFN(this->simplifiedUniverse.strandTo[strandIdx1] ==
                       UNCONNECTED,
                     "Expect at least one end of strand 1 to be unconnected.");
  INVALIDARG_EXP_IFN(this->simplifiedUniverse.strandTo[strandIdx2] ==
                       UNCONNECTED,
                     "Expect at least one end of strand 2 to be unconnected.");

  // Create a new combined strand
  int combinedBeads = this->simplifiedUniverse.beadsInStrand[strandIdx1] +
                      this->simplifiedUniverse.beadsInStrand[strandIdx2];

  // Determine the connections of the new combined strand
  const long int xlinkFrom2 = this->simplifiedUniverse.strandFrom[strandIdx2];
  long int newFrom = this->simplifiedUniverse.strandFrom[strandIdx1];
  long int newTo = xlinkFrom2;

  if (newFrom < 0) {
    std::swap(newFrom, newTo);
  }

  // Use the properties of the first strand for the combined strand
  // also, use the index of the first strand to write our new things into
  assert(newFrom >= 0 || newTo < 0);
  this->simplifiedUniverse.strandFrom[strandIdx1] = newFrom;
  this->simplifiedUniverse.strandTo[strandIdx1] = newTo;
  this->simplifiedUniverse.beadsInStrand[strandIdx1] = combinedBeads;

  if (xlinkFrom2 >= 0) {
    std::vector<long int>& strandsOfXlink =
      this->simplifiedUniverse.strandsOfXlink[static_cast<size_t>(xlinkFrom2)];
    auto it = std::find(strandsOfXlink.begin(),
                        strandsOfXlink.end(),
                        static_cast<long int>(strandIdx2));
    if (it != strandsOfXlink.end()) {
      *it = static_cast<long int>(strandIdx1);
    }
    this->simplifiedUniverse.strandFrom[strandIdx2] = UNCONNECTED;
  }

  // Remove the old strand
  this->removeStrand(strandIdx2);
}

long int
MCUniverseGenerator::linkStrandToStrand(
  const size_t strandIdx,
  const std::vector<size_t>& candidateStrands,
  const double cInfinity)
{
  if (candidateStrands.size() < 2) {
    return -1; // Need at least 2 free ends to make a link
  }

  // Calculate probabilities for all possible pairs
  std::vector<double> probabilities;
  probabilities.reserve(candidateStrands.size() - 1); // Exclude self-linking
  std::vector<size_t> validCandidates;
  validCandidates.reserve(candidateStrands.size() - 1);

  for (size_t otherEnd : candidateStrands) {
    if (otherEnd == strandIdx) {
      continue; // Skip self-linking
    }
    double prob = this->calculateStrandCombinationProbability(
      strandIdx, otherEnd, cInfinity);
    probabilities.push_back(prob);
    validCandidates.push_back(otherEnd);
  }

  if (probabilities.empty()) {
    return -1;
  }

  // Select a pair based on probability weights
  std::discrete_distribution<size_t> pairDist(probabilities.begin(),
                                              probabilities.end());
  size_t selectedIdx = pairDist(this->rng);
  size_t selectedOtherStrand = validCandidates[selectedIdx];

  // Combine the strands
  this->combineStrands(strandIdx, selectedOtherStrand);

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

  // Count initial free ends
  std::vector<size_t> freeStrandEnds = this->findFreeStrandEnds();
  std::ranges::shuffle(freeStrandEnds, this->rng);
  size_t initialFreeEndCount = freeStrandEnds.size();

  if (initialFreeEndCount == 0) {
    return; // No free ends to link
  }

  double nTotalStrandEnds =
    static_cast<double>(this->simplifiedUniverse.strandFrom.size()) * 2.;

  for (size_t startingCandidateIdx = 0;
       startingCandidateIdx < freeStrandEnds.size();
       ++startingCandidateIdx) {

    double currentConversion =
      (nTotalStrandEnds - static_cast<double>(freeStrandEnds.size())) /
      nTotalStrandEnds;
    if (currentConversion >= targetStrandConversion) {
      std::cout << "Target strand conversion " << targetStrandConversion
                << " reached: " << currentConversion << " with "
                << freeStrandEnds.size() << " free ends of " << nTotalStrandEnds
                << " remaining." << std::endl;
      break;
    }

    size_t startingCandidate = freeStrandEnds[startingCandidateIdx];
    long int targetStrand =
      this->linkStrandToStrand(startingCandidate, freeStrandEnds, cInfinity);

    if (targetStrand < 0) {
      std::cerr << "No suitable target strand found for candidate strand "
                << startingCandidate << ". Skipping." << std::endl;
      continue;
    }
    // we need to renumber the freeEnds (since merging the two strands led to
    // them having now a new index, namely the `startingCandidate`) and remove
    // the first occurrence of the two strands,
    // startingCandidate and targetStrand
    // Remove first occurrence of startingCandidate
    freeStrandEnds.erase(freeStrandEnds.begin() +
                         static_cast<std::ptrdiff_t>(startingCandidateIdx));

    // Remove first occurrence of targetStrand
    auto it2 =
      std::find(freeStrandEnds.begin(), freeStrandEnds.end(), targetStrand);
    RUNTIME_EXP_IFN(it2 != freeStrandEnds.end(),
                    "Expected to find targetStrand");
    freeStrandEnds.erase(it2);

    size_t indexOfRemoved =
      std::max(startingCandidate, static_cast<size_t>(targetStrand));
    for (size_t i = 0; i < freeStrandEnds.size(); ++i) {
      if (freeStrandEnds[i] > indexOfRemoved) {
        freeStrandEnds[i]--;
      } else if (freeStrandEnds[i] == indexOfRemoved) {
        freeStrandEnds[i] =
          std::min(startingCandidate, static_cast<size_t>(targetStrand));
      }
    }

#ifndef NDEBUG
    for (const size_t freeEnd : freeStrandEnds) {
      assert(freeEnd < this->simplifiedUniverse.strandFrom.size());
    }
#endif

    // add some protection against infinite loops
    if (freeStrandEnds.size() < 2) {
      std::cerr << "Only " << freeStrandEnds.size()
                << " free ends left, stopping linking strands to strands."
                << std::endl;
      break; // No point in continuing with only 2 or fewer ends
    }

    startingCandidateIdx -= 1;
  }

  this->validateInternalState();
}
}
