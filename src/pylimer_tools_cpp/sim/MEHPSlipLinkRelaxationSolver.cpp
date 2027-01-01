#include "MEHPSlipLinkRelaxationSolver.h"
#include "../utils/AMGSolver.h"
#include "../utils/utilityMacros.h"
#include "MEHPNetworkInternal.h"
#include <Eigen/Cholesky>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pylimer_tools::sim::mehp {

namespace detail {

  void computeClampedHookeanForces(
    const MEHPNetwork& net,
    const Eigen::VectorXd& u,
    const double kappa,
    const bool is2D,
    const double oneOverSpringPartitionUpperLimit,
    Eigen::VectorXd& forces)
  {
    forces.setZero(3 * static_cast<Eigen::Index>(net.nrOfLinks));

    // The force of each spring is independent of all others, whereas adding it
    // to the links is a scatter, which stays serial (and thus reproducible).
    const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
    Eigen::VectorXd springForces(3 * nSprings);
#pragma omp parallel for schedule(static) if (nSprings > kMinSpringsForOpenMP)
    for (Eigen::Index sE = 0; sE < nSprings; ++sE) {
      const int idxA = net.springIndexA[sE];
      const int idxB = net.springIndexB[sE];
      if (idxA < 0 || idxB < 0 || idxA == idxB) {
        springForces.segment<3>(3 * sE).setZero();
        continue;
      }

      const Eigen::Vector3d springVec =
        net.computeSpringVectorUnchecked(u,
                                         sE,
                                         static_cast<Eigen::Index>(idxA),
                                         static_cast<Eigen::Index>(idxB),
                                         is2D);

      const double invContour =
        computeSpringStiffness(net, sE, oneOverSpringPartitionUpperLimit);
      springForces.segment<3>(3 * sE) = (kappa * invContour) * springVec;
    }

    for (Eigen::Index sE = 0; sE < nSprings; ++sE) {
      const int idxA = net.springIndexA[sE];
      const int idxB = net.springIndexB[sE];
      if (idxA < 0 || idxB < 0 || idxA == idxB) {
        continue;
      }
      forces.segment<3>(3 * static_cast<Eigen::Index>(idxA)) +=
        springForces.segment<3>(3 * sE);
      forces.segment<3>(3 * static_cast<Eigen::Index>(idxB)) -=
        springForces.segment<3>(3 * sE);
    }
  }

} // namespace detail

namespace {

  constexpr size_t kDefaultSimplificationFrequency = 10;
  constexpr int kMaxInnerIterations = 50;
  constexpr Eigen::Index kAndersonWindowSize = 6;
  // Reduction of the force residual demanded from each linear solve while
  // slip-links are sliding. Larger values save PCG iterations, but let the
  // iteration settle further from the equilibrium found by exact solves.
  constexpr double kSlidingLinearResidualReduction = 1e-3;

  /**
   * @brief The contour length of the strand a spring belongs to, or of the
   * spring itself if it belongs to none
   */
  [[nodiscard]] double strandContourLengthOfSpring(const MEHPNetwork& net,
                                                   const Eigen::Index springIdx)
  {
    const long int strandIdx = net.strandIndexOfSpring[springIdx];
    return strandIdx >= 0 ? net.strandContourLength[strandIdx]
                          : net.springContourLength[springIdx];
  }

  void zeroZComponentsIf2D(Eigen::VectorXd& vec,
                           const size_t nrOfLinks,
                           const bool is2D)
  {
    if (!is2D || nrOfLinks == 0) {
      return;
    }
    vec.reshaped(3, static_cast<Eigen::Index>(nrOfLinks)).row(2).setZero();
  }

  /**
   * @brief The latest fixed-point iterations u -> g(u), as changes of the
   * outputs g and of the residuals f = g(u) - u.
   */
  struct AndersonAccelerationState
  {
    bool hasPrev = false;
    Eigen::VectorXd gPrev;
    Eigen::VectorXd fPrev;
    // Ring buffers with one column per stored iteration, in the same (but not
    // chronological) order, which the least-squares problem does not depend on
    Eigen::MatrixXd deltaG;
    Eigen::MatrixXd deltaF;
    /** deltaF^T * deltaF */
    Eigen::Matrix<double, kAndersonWindowSize, kAndersonWindowSize> gram;
    Eigen::Index nrOfColumns = 0;
    Eigen::Index nextColumn = 0;

    void reset()
    {
      hasPrev = false;
      nrOfColumns = 0;
      nextColumn = 0;
    }

    /** Append the differences to the previous iteration, if there is any */
    void pushDifferences(const Eigen::VectorXd& g, const Eigen::VectorXd& f)
    {
      if (!hasPrev) {
        return;
      }
      if (gPrev.size() != g.size()) {
        reset();
        return;
      }
      if (deltaF.rows() != f.size()) {
        deltaG.resize(g.size(), kAndersonWindowSize);
        deltaF.resize(f.size(), kAndersonWindowSize);
      }
      const Eigen::Index column = nextColumn;
      deltaG.col(column) = g - gPrev;
      deltaF.col(column) = f - fPrev;
      nextColumn = (column + 1) % kAndersonWindowSize;
      nrOfColumns = std::min(nrOfColumns + 1, kAndersonWindowSize);

      // all other products are unchanged
      gram.col(column).head(nrOfColumns).noalias() =
        deltaF.leftCols(nrOfColumns).transpose() * deltaF.col(column);
      gram.row(column).head(nrOfColumns) =
        gram.col(column).head(nrOfColumns).transpose();
    }

    void remember(const Eigen::VectorXd& g, const Eigen::VectorXd& f)
    {
      gPrev = g;
      fPrev = f;
      hasPrev = true;
    }
  };

  bool computeAndersonCandidate(AndersonAccelerationState& aaState,
                                const Eigen::VectorXd& u,
                                const Eigen::VectorXd& gOut,
                                const size_t nrOfLinks,
                                const bool is2D,
                                Eigen::VectorXd& outFCurr,
                                Eigen::VectorXd& outCandidate)
  {
    outFCurr = gOut - u;
    zeroZComponentsIf2D(outFCurr, nrOfLinks, is2D);
    aaState.pushDifferences(gOut, outFCurr);

    outCandidate = gOut;
    const Eigen::Index mK = aaState.nrOfColumns;
    if (mK == 0) {
      return false;
    }

    Eigen::MatrixXd gram = aaState.gram.topLeftCorner(mK, mK);
    gram.diagonal().array() +=
      1e-10 * std::max(1e-30, gram.diagonal().maxCoeff());

    const Eigen::LDLT<Eigen::MatrixXd> ldlt(gram);
    if (ldlt.info() == Eigen::Success) {
      const Eigen::VectorXd gamma =
        ldlt.solve(aaState.deltaF.leftCols(mK).transpose() * outFCurr);
      if (gamma.allFinite() && gamma.cwiseAbs().maxCoeff() <= 100.0) {
        outCandidate.noalias() -= aaState.deltaG.leftCols(mK) * gamma;
        zeroZComponentsIf2D(outCandidate, nrOfLinks, is2D);
        if (outCandidate.allFinite()) {
          return true;
        }
        outCandidate = gOut;
      }
    }
    aaState.reset();
    return false;
  }

  void assembleClampedLaplacianSystem(
    const MEHPNetwork& net,
    const Eigen::VectorXd& u,
    const double kappa,
    const bool is2D,
    const double oneOverSpringPartitionUpperLimit,
    Eigen::SparseMatrix<double>* const outL,
    Eigen::MatrixXd& outB)
  {
    const Eigen::Index nLinks = static_cast<Eigen::Index>(net.nrOfLinks);
    const int numCols = is2D ? 2 : 3;

    std::vector<Eigen::Triplet<double>> triplets;
    std::vector<double> diag;
    if (outL != nullptr) {
      triplets.reserve(net.nrOfLinks + net.nrOfSprings * 2);
      diag.assign(net.nrOfLinks, 0.0);
    }
    outB = Eigen::MatrixXd::Zero(nLinks, numCols);

    for (size_t s = 0; s < net.nrOfSprings; ++s) {
      const Eigen::Index sE = static_cast<Eigen::Index>(s);
      const int idxAInt = net.springIndexA[sE];
      const int idxBInt = net.springIndexB[sE];
      if (idxAInt < 0 || idxBInt < 0 || idxAInt == idxBInt) {
        continue;
      }

      const Eigen::Index idxA = static_cast<Eigen::Index>(idxAInt);
      const Eigen::Index idxB = static_cast<Eigen::Index>(idxBInt);

      const double invContour = detail::computeSpringStiffness(
        net, sE, oneOverSpringPartitionUpperLimit);
      const double w = kappa * invContour;

      if (outL != nullptr) {
        triplets.emplace_back(idxAInt, idxBInt, -w);
        triplets.emplace_back(idxBInt, idxAInt, -w);
        diag[static_cast<size_t>(idxA)] += w;
        diag[static_cast<size_t>(idxB)] += w;
      }

      Eigen::Vector3d offset = net.springBoxOffset.segment<3>(3 * sE);
      if (net.assumeBoxLargeEnough) {
        const Eigen::Index a3 = 3 * idxA;
        const Eigen::Index b3 = 3 * idxB;
        const Eigen::Vector3d rawDiff =
          (net.coordinates.segment<3>(b3) + u.segment<3>(b3)) -
          (net.coordinates.segment<3>(a3) + u.segment<3>(a3));
        Eigen::Vector3d springVec = rawDiff + offset;
        net.box.handlePBC(springVec);
        offset = springVec - rawDiff;
      }

      for (int c = 0; c < numCols; ++c) {
        outB(idxA, c) += w * offset[c];
        outB(idxB, c) -= w * offset[c];
      }
    }

    if (outL != nullptr) {
      for (size_t i = 0; i < net.nrOfLinks; ++i) {
        triplets.emplace_back(
          static_cast<int>(i), static_cast<int>(i), diag[i]);
      }

      outL->resize(nLinks, nLinks);
      if (triplets.empty()) {
        outL->setZero();
      } else {
        outL->setFromTriplets(triplets.begin(), triplets.end());
        outL->makeCompressed();
      }
    }
  }

  [[nodiscard]] bool isMcLinkSwappingMode(const LinkSwappingMode mode)
  {
    return mode == LinkSwappingMode::ALL_MC ||
           mode == LinkSwappingMode::ALL_MC_CYCLE ||
           mode == LinkSwappingMode::ALL_MC_TRY ||
           mode == LinkSwappingMode::ALL_MC_TRY_CYCLE;
  }

  /**
   * @brief Build per-link non-looping incident spring index lists in
   * O(nrOfSprings).
   */
  void buildSpringIndicesOfLinks(
    const MEHPNetwork& net,
    std::vector<std::vector<size_t>>& springIndicesOfLinks)
  {
    springIndicesOfLinks.resize(net.nrOfLinks);
    for (std::vector<size_t>& springs : springIndicesOfLinks) {
      springs.clear();
    }
    for (size_t s = 0; s < net.nrOfSprings; ++s) {
      const Eigen::Index sE = static_cast<Eigen::Index>(s);
      const int idxA = net.springIndexA[sE];
      const int idxB = net.springIndexB[sE];
      if (idxA >= 0 && idxB >= 0 && idxA != idxB) {
        springIndicesOfLinks[static_cast<size_t>(idxA)].push_back(s);
        springIndicesOfLinks[static_cast<size_t>(idxB)].push_back(s);
      }
    }
  }

  /**
   * @brief Compute the L2 residual norm of the net link forces for a
   * linear Hookean network with clamped partial-spring contour weights.
   */
  [[nodiscard]] double computeDisplacementResidualNorm(
    const MEHPNetwork& net,
    const Eigen::VectorXd& u,
    const double kappa,
    const bool is2D,
    const double oneOverSpringPartitionUpperLimit,
    Eigen::VectorXd& forcesScratch)
  {
    if (net.nrOfLinks == 0 || net.nrOfSprings == 0 || kappa == 0.0) {
      return 0.0;
    }

    detail::computeClampedHookeanForces(
      net, u, kappa, is2D, oneOverSpringPartitionUpperLimit, forcesScratch);
    return forcesScratch.norm();
  }

  /**
   * @brief The force residual which is indistinguishable from zero, given the
   * tensions of the springs.
   */
  [[nodiscard]] double computeRoundOffResidual(const MEHPNetwork& net,
                                               const Eigen::VectorXd& u,
                                               const double kappa,
                                               const bool is2D)
  {
    constexpr double relativeRoundOff = 1e-12;
    const Eigen::VectorXd vectors = net.evaluateSpringVectors(u, is2D);
    double squaredTensions = 0.0;
    for (size_t springIdx = 0; springIdx < net.nrOfSprings; ++springIdx) {
      const Eigen::Index sIdx = static_cast<Eigen::Index>(springIdx);
      // the full strand, to not overestimate the tension of short partitions
      const double contourLength = strandContourLengthOfSpring(net, sIdx);
      if (contourLength > 0.0) {
        squaredTensions += vectors.segment<3>(3 * sIdx).squaredNorm() /
                           (contourLength * contourLength);
      }
    }
    return relativeRoundOff * kappa * std::sqrt(squaredTensions);
  }

  /**
   * @brief Compute an Anderson-accelerated iterate from fixed-point output
   * gOut, optionally re-equilibrating sliding partitions, and fall back to gOut
   * if the residual grows beyond the safeguard threshold.
   */
  void applyAndersonStepWithSafeguard(
    MEHPNetwork& net,
    AndersonAccelerationState& aaState,
    Eigen::VectorXd& u,
    const Eigen::VectorXd& gOut,
    const double kappa,
    const bool is2D,
    const bool useSlidingPass,
    const double oneOverSpringPartitionUpperLimit,
    const double currentResidual,
    const double referenceResidual,
    const size_t iterationsDone,
    Eigen::VectorXd& forcesScratch,
    double& outNextResidual)
  {
    Eigen::VectorXd fCurr;
    Eigen::VectorXd nextU;
    const bool usedAaCandidate = computeAndersonCandidate(
      aaState, u, gOut, net.nrOfLinks, is2D, fCurr, nextU);

    double nextRes = 0.0;
    if (usedAaCandidate && useSlidingPass) {
      Eigen::VectorXd basePartitions = net.springPartitions;
      Eigen::VectorXd baseContour = net.springContourLength;
      net.equilibrateSpringPartitions(
        nextU, oneOverSpringPartitionUpperLimit, is2D);
      nextRes =
        computeDisplacementResidualNorm(net,
                                        nextU,
                                        kappa,
                                        is2D,
                                        oneOverSpringPartitionUpperLimit,
                                        forcesScratch);
      const double safeguardLimit =
        5.0 * std::max(currentResidual, referenceResidual * 1e-12);
      if (!std::isfinite(nextRes) || nextRes > safeguardLimit) {
        net.springPartitions = std::move(basePartitions);
        net.springContourLength = std::move(baseContour);
        aaState.reset();
        nextU = gOut;
        nextRes =
          computeDisplacementResidualNorm(net,
                                          nextU,
                                          kappa,
                                          is2D,
                                          oneOverSpringPartitionUpperLimit,
                                          forcesScratch);
      } else {
        aaState.remember(gOut, fCurr);
      }
    } else {
      nextRes =
        computeDisplacementResidualNorm(net,
                                        nextU,
                                        kappa,
                                        is2D,
                                        oneOverSpringPartitionUpperLimit,
                                        forcesScratch);
      const double safeguardLimit =
        5.0 * std::max(currentResidual, referenceResidual * 1e-12);
      if (usedAaCandidate &&
          (!std::isfinite(nextRes) || nextRes > safeguardLimit)) {
        aaState.reset();
        nextU = gOut;
        nextRes =
          computeDisplacementResidualNorm(net,
                                          nextU,
                                          kappa,
                                          is2D,
                                          oneOverSpringPartitionUpperLimit,
                                          forcesScratch);
      } else {
        aaState.remember(gOut, fCurr);
      }
    }

    RUNTIME_EXP_IFN(std::isfinite(nextRes),
                    "Non-finite residual norm computed in iteration " +
                      std::to_string(iterationsDone + 1) + ".");
    u = std::move(nextU);
    outNextResidual = nextRes;
  }

  /**
   * @brief Relax interior entanglement link partitions/positions and then
   * crosslink positions in Gauss-Seidel passes without assuming contiguous
   * index ranges for crosslinks vs. slip-links.
   */
  [[nodiscard]] double performSlidingRelaxationPass(
    MEHPNetwork& net,
    Eigen::VectorXd& u,
    const MEHPSlipLinkSolverConfig& cfg,
    const std::vector<std::vector<size_t>>& springIndicesOfLinks,
    const bool is2D)
  {
    double maxDistanceMoved = 0.0;

    for (size_t linkIdx = 0; linkIdx < net.nrOfLinks; ++linkIdx) {
      if (!net.linkIsEntanglement[static_cast<Eigen::Index>(linkIdx)]) {
        continue;
      }
      int innerIterationsDone = 0;
      do {
        const double partitionRes = net.updateSpringPartitionAtLink(
          linkIdx, u, cfg.oneOverSpringPartitionUpperLimit, is2D);
        const double displacementDone =
          net.displaceToMeanPosition(u,
                                     linkIdx,
                                     is2D,
                                     cfg.oneOverSpringPartitionUpperLimit,
                                     springIndicesOfLinks[linkIdx]);
        maxDistanceMoved = std::max(maxDistanceMoved, displacementDone);
        innerIterationsDone += 1;
        if (partitionRes == 0.0 && displacementDone == 0.0) {
          break;
        }
      } while (cfg.doInnerIterations &&
               innerIterationsDone < kMaxInnerIterations);
    }

    for (size_t linkIdx = 0; linkIdx < net.nrOfLinks; ++linkIdx) {
      if (net.linkIsEntanglement[static_cast<Eigen::Index>(linkIdx)]) {
        continue;
      }
      const double displacementDone =
        net.displaceToMeanPosition(u,
                                   linkIdx,
                                   is2D,
                                   cfg.oneOverSpringPartitionUpperLimit,
                                   springIndicesOfLinks[linkIdx]);
      maxDistanceMoved = std::max(maxDistanceMoved, displacementDone);
    }

    // The pairwise updates above cannot move contour length past a spring at
    // its minimum length. Doing so last also means that the force residual is
    // evaluated with the partitions in equilibrium.
    net.equilibrateSpringPartitions(
      u, cfg.oneOverSpringPartitionUpperLimit, is2D);

    return maxDistanceMoved;
  }

} // namespace

SlipLinkRelaxationSolver::SlipLinkRelaxationSolver(
  const MEHPSlipLinkSolverConfig& solverConfig)
  : config(solverConfig)
{
}

MEHPSolveResult
SlipLinkRelaxationSolver::solve(MEHPNetwork& net,
                                Eigen::VectorXd& u,
                                const MEHPForceEvaluator& forceEvaluator,
                                const bool is2D,
                                const MEHPSolveCallbacks& callbacks) const
{
  // 1. Validate preconditions and configuration early
  INVALIDARG_EXP_IFN(
    forceEvaluator.isLinear(),
    "SlipLinkRelaxationSolver requires a linear Hookean force evaluator.");
  INVALIDARG_EXP_IFN(
    !(this->config.slipMode == SlipMode::SLIDING &&
      net.springIsEntanglement.size() > 0 && net.springIsEntanglement.any()),
    "SlipMode::SLIDING cannot be used when the network contains spring-mode "
    "entanglement coupling springs; use SlipMode::FIXED or "
    "EntanglementMode::MERGED_LINKS.");
  INVALIDARG_EXP_IFN(u.size() == static_cast<Eigen::Index>(3 * net.nrOfLinks),
                     "Displacement vector u size (" + std::to_string(u.size()) +
                       ") does not match 3 * net.nrOfLinks (" +
                       std::to_string(3 * net.nrOfLinks) + ").");
  INVALIDARG_EXP_IFN(
    this->config.simplificationMode !=
      StructureSimplificationMode::X1F_X2F_THEN_INACTIVE,
    "StructureSimplificationMode::X1F_X2F_THEN_INACTIVE is not supported; "
    "use INACTIVE_THEN_X2F instead.");
  INVALIDARG_EXP_IFN(
    std::isfinite(this->config.inactiveRemovalCutoff) &&
      (this->config.inactiveRemovalCutoff > 0.0 ||
       this->config.simplificationMode ==
         StructureSimplificationMode::NO_SIMPLIFICATION),
    "inactiveRemovalCutoff must be finite and positive when simplification is "
    "enabled.");
  INVALIDARG_EXP_IFN(this->config.maxNrOfSteps >= 0,
                     "maxNrOfSteps must be non-negative.");
  INVALIDARG_EXP_IFN(std::isfinite(this->config.xtol) &&
                       this->config.xtol >= 0.0,
                     "xtol must be finite and non-negative.");
  INVALIDARG_EXP_IFN(std::isfinite(this->config.initialResidualToUse),
                     "initialResidualToUse must be finite.");
  INVALIDARG_EXP_IFN(
    std::isfinite(this->config.oneOverSpringPartitionUpperLimit),
    "oneOverSpringPartitionUpperLimit must be finite.");
  INVALIDARG_EXP_IFN(!std::isnan(this->config.springBreakingLength),
                     "springBreakingLength must not be NaN.");

  switch (this->config.method) {
    case SlipLinkRelaxationMethod::GAUSS_SEIDEL:
    case SlipLinkRelaxationMethod::ANDERSON_ACCELERATED:
    case SlipLinkRelaxationMethod::ALTERNATING_AMG:
      break;
    default:
      throw std::invalid_argument("Unsupported SlipLinkRelaxationMethod.");
  }

  const double kappa = forceEvaluator.getKappa();
  INVALIDARG_EXP_IFN(std::isfinite(kappa) && kappa >= 0.0,
                     "Force evaluator kappa must be finite and non-negative.");

  net.validate(u);

  MEHPSolveResult result;
  result.oneOverSpringPartitionUpperLimitUsed =
    this->config.oneOverSpringPartitionUpperLimit;

  // 2. Empty network fast path
  if (net.nrOfLinks == 0 || net.nrOfSprings == 0) {
    result.exitReason = ExitReason::X_TOLERANCE;
    result.energy = 0.0;
    result.residual = 0.0;
    return result;
  }

  zeroZComponentsIf2D(u, net.nrOfLinks, is2D);

  // 3. Zero spring constant implies zero forces everywhere
  if (kappa == 0.0) {
    result.exitReason = ExitReason::X_TOLERANCE;
    result.residual = 0.0;
    result.energy = forceEvaluator.evaluateNetworkEnergyAndGradient(
      net, net.evaluateSpringVectors(u, is2D), is2D, nullptr);
    return result;
  }

  Eigen::VectorXd forcesScratch;
  const double actualInitialResidual = computeDisplacementResidualNorm(
    net,
    u,
    kappa,
    is2D,
    this->config.oneOverSpringPartitionUpperLimit,
    forcesScratch);
  double referenceResidual = (this->config.initialResidualToUse > 0.0)
                               ? this->config.initialResidualToUse
                               : actualInitialResidual;
  double currentResidual = actualInitialResidual;
  // Forces cannot be balanced better than round-off allows. Without this floor,
  // a relative `xtol` is unreachable when starting from an equilibrium.
  const double roundOffResidual = computeRoundOffResidual(net, u, kappa, is2D);
  const auto targetResidual = [&]() {
    return std::max(this->config.xtol * referenceResidual, roundOffResidual);
  };

  size_t iterationsDone = 0;
  bool wasInterrupted = false;
  int totalRelocations = 0;
  int totalShifts = 0;

  const bool hasSimplification =
    (this->config.simplificationMode !=
     StructureSimplificationMode::NO_SIMPLIFICATION) ||
    (this->config.springBreakingLength > 0.0);

  std::vector<std::vector<size_t>> springIndicesOfLinks;
  if (this->config.slipMode == SlipMode::SLIDING &&
      net.nrOfLinks > net.nrOfNodes) {
    buildSpringIndicesOfLinks(net, springIndicesOfLinks);
  }

  AndersonAccelerationState aaState;
  pylimer_tools::utils::AMGSolver amgSolver;
  Eigen::VectorXd lastAmgContourLengths;
  bool amgNeedsRebuild = true;
  double lastAmgDiagMax = 0.0;

  if (this->config.maxNrOfSteps > 0) {
    do {
      const bool canSlipAndSwap =
        (this->config.slipMode == SlipMode::SLIDING) &&
        (net.nrOfLinks > net.nrOfNodes);

      // Periodic slip-link swapping / crosslink branch-hopping pass
      if (canSlipAndSwap &&
          this->config.linkSwappingMode != LinkSwappingMode::NO_SWAPPING &&
          this->config.swappingFrequency > 0 &&
          (iterationsDone %
           static_cast<size_t>(this->config.swappingFrequency)) == 0) {
        const long int crosslinkSwapsBefore =
          static_cast<long int>(net.nrOfCrosslinkSwapsEndured.sum());
        const size_t totalSwapsInPass = net.performSlipLinkSwaps(
          u,
          this->config.linkSwappingMode,
          this->config.oneOverSpringPartitionUpperLimit,
          this->config.nrOfCrosslinkSwapsAllowedPerSlipLink,
          is2D);
        const long int crosslinkSwapsAfter =
          static_cast<long int>(net.nrOfCrosslinkSwapsEndured.sum());
        const long int relocationsInPass =
          std::max<long int>(0, crosslinkSwapsAfter - crosslinkSwapsBefore);
        const long int shiftsInPass = std::max<long int>(
          0, static_cast<long int>(totalSwapsInPass) - relocationsInPass);
        totalRelocations += static_cast<int>(relocationsInPass);
        totalShifts += static_cast<int>(shiftsInPass);
        if (totalSwapsInPass > 0 ||
            isMcLinkSwappingMode(this->config.linkSwappingMode)) {
          buildSpringIndicesOfLinks(net, springIndicesOfLinks);
          aaState.reset();
          amgNeedsRebuild = true;
        }
      }

      // Partition & coordinate update pass (re-check nrOfLinks > nrOfNodes)
      const bool useSlidingPass =
        (this->config.slipMode == SlipMode::SLIDING) &&
        (net.nrOfLinks > net.nrOfNodes);

      if (this->config.method == SlipLinkRelaxationMethod::GAUSS_SEIDEL) {
        const double maxDistanceMoved =
          useSlidingPass
            ? performSlidingRelaxationPass(
                net, u, this->config, springIndicesOfLinks, is2D)
            : net.displaceToMeanPosition(
                u, is2D, this->config.oneOverSpringPartitionUpperLimit);

        RUNTIME_EXP_IFN(std::isfinite(maxDistanceMoved),
                        "Non-finite displacement computed in iteration " +
                          std::to_string(iterationsDone + 1) + ".");

        currentResidual = computeDisplacementResidualNorm(
          net,
          u,
          kappa,
          is2D,
          this->config.oneOverSpringPartitionUpperLimit,
          forcesScratch);
        RUNTIME_EXP_IFN(std::isfinite(currentResidual),
                        "Non-finite residual norm computed in iteration " +
                          std::to_string(iterationsDone + 1) + ".");
      } else if (this->config.method ==
                 SlipLinkRelaxationMethod::ANDERSON_ACCELERATED) {
        Eigen::VectorXd gOut = u;
        const double maxDistanceMoved =
          useSlidingPass
            ? performSlidingRelaxationPass(
                net, gOut, this->config, springIndicesOfLinks, is2D)
            : net.displaceToMeanPosition(
                gOut, is2D, this->config.oneOverSpringPartitionUpperLimit);

        RUNTIME_EXP_IFN(std::isfinite(maxDistanceMoved),
                        "Non-finite displacement computed in iteration " +
                          std::to_string(iterationsDone + 1) + ".");
        zeroZComponentsIf2D(gOut, net.nrOfLinks, is2D);

        applyAndersonStepWithSafeguard(
          net,
          aaState,
          u,
          gOut,
          kappa,
          is2D,
          useSlidingPass,
          this->config.oneOverSpringPartitionUpperLimit,
          currentResidual,
          referenceResidual,
          iterationsDone,
          forcesScratch,
          currentResidual);
      } else {
        // SlipLinkRelaxationMethod::ALTERNATING_AMG
        const Eigen::Index nLinks = static_cast<Eigen::Index>(net.nrOfLinks);
        const int numCols = is2D ? 2 : 3;

        double maxContourRelChange = 0.0;
        const bool contourSizeChanged =
          (lastAmgContourLengths.size() != net.springContourLength.size());
        if (!contourSizeChanged && lastAmgContourLengths.size() > 0) {
          const auto current = net.springContourLength.array();
          const auto previous = lastAmgContourLengths.array();
          maxContourRelChange =
            ((current - previous).abs() / current.max(previous).max(1e-15))
              .maxCoeff();
        }
        const double contourRebuildTol = 1e-12;
        const bool shouldRecomputeAmg =
          amgNeedsRebuild || !amgSolver.isComputed() || contourSizeChanged ||
          (maxContourRelChange > contourRebuildTol);

        Eigen::SparseMatrix<double> laplacian;
        Eigen::SparseMatrix<double>* const outLaplacian =
          shouldRecomputeAmg ? &laplacian : nullptr;
        Eigen::MatrixXd rhsB;
        assembleClampedLaplacianSystem(
          net,
          u,
          kappa,
          is2D,
          this->config.oneOverSpringPartitionUpperLimit,
          outLaplacian,
          rhsB);

        if (shouldRecomputeAmg) {
          const Eigen::VectorXd laplacianDiagonal = laplacian.diagonal();
          lastAmgDiagMax = detail::maxAbsCoeffOrZero(laplacianDiagonal);
        }
        const double zeroRhsTol = detail::computeZeroRhsTolerance(
          lastAmgDiagMax, detail::maxAbsCoeffOrZero(net.coordinates));

        Eigen::VectorXd gOut = u;
        if (detail::isEffectivelyZeroRhs(rhsB, zeroRhsTol)) {
          gOut = -net.coordinates;
          zeroZComponentsIf2D(gOut, net.nrOfLinks, is2D);
        } else {
          if (shouldRecomputeAmg) {
            amgSolver.compute(laplacian);
            lastAmgContourLengths = net.springContourLength;
            amgNeedsRebuild = false;
          }

          Eigen::MatrixXd xCoords = (net.coordinates + u)
                                      .reshaped(3, nLinks)
                                      .topRows(numCols)
                                      .transpose();

          double amgTol = 0.0;
          if (!useSlidingPass) {
            amgTol = std::clamp(
              std::max(this->config.xtol * 0.05, 1e-14), 1e-14, 1e-9);
          } else {
            // The partitions change after this solve anyway, so solving to full
            // precision is wasted effort while the outer residual is still
            // large. `currentResidual` is the residual of this linear system at
            // the warm start, whereas the PCG tolerance is relative to |B|.
            // It must nevertheless allow to reach the requested outer
            // residual, which can be far below 1e-10 |B|.
            const double tightestTol = std::clamp(
              0.1 * this->config.xtol * referenceResidual / rhsB.norm(),
              1e-14,
              1e-10);
            amgTol = std::clamp(kSlidingLinearResidualReduction *
                                  currentResidual / rhsB.norm(),
                                tightestTol,
                                1e-2);
          }

          int amgIters = 0;
          amgSolver.solve(rhsB,
                          xCoords,
                          amgTol,
                          /*maxIters=*/500,
                          amgIters,
                          /*projectPerComponentZeroModes=*/true);

          gOut.reshaped(3, nLinks).topRows(numCols) = xCoords.transpose();
          gOut -= net.coordinates;
          zeroZComponentsIf2D(gOut, net.nrOfLinks, is2D);
        }

        if (useSlidingPass) {
          net.equilibrateSpringPartitions(
            gOut, this->config.oneOverSpringPartitionUpperLimit, is2D);
          applyAndersonStepWithSafeguard(
            net,
            aaState,
            u,
            gOut,
            kappa,
            is2D,
            /*useSlidingPass=*/true,
            this->config.oneOverSpringPartitionUpperLimit,
            currentResidual,
            referenceResidual,
            iterationsDone,
            forcesScratch,
            currentResidual);
        } else {
          u = std::move(gOut);
          currentResidual = computeDisplacementResidualNorm(
            net,
            u,
            kappa,
            is2D,
            this->config.oneOverSpringPartitionUpperLimit,
            forcesScratch);
          RUNTIME_EXP_IFN(std::isfinite(currentResidual),
                          "Non-finite residual norm computed in iteration " +
                            std::to_string(iterationsDone + 1) + ".");
        }
      }

      iterationsDone += 1;

      const bool convergedBeforeSimplification =
        (currentResidual <= targetResidual());
      if (hasSimplification &&
          ((iterationsDone % kDefaultSimplificationFrequency) == 0 ||
           convergedBeforeSimplification)) {
        const size_t nChanges = net.simplify(u,
                                             this->config.simplificationMode,
                                             this->config.inactiveRemovalCutoff,
                                             is2D,
                                             this->config.springBreakingLength);
        if (nChanges > 0) {
          aaState.reset();
          amgNeedsRebuild = true;
          currentResidual = computeDisplacementResidualNorm(
            net,
            u,
            kappa,
            is2D,
            this->config.oneOverSpringPartitionUpperLimit,
            forcesScratch);
          RUNTIME_EXP_IFN(
            std::isfinite(currentResidual),
            "Non-finite residual norm after simplification in iteration " +
              std::to_string(iterationsDone) + ".");
          if (referenceResidual <= 0.0 && currentResidual > 0.0) {
            referenceResidual = currentResidual;
          }
          if (this->config.slipMode == SlipMode::SLIDING &&
              net.nrOfLinks > net.nrOfNodes) {
            buildSpringIndicesOfLinks(net, springIndicesOfLinks);
          }
        }
      }

      if (callbacks.onStep) {
        callbacks.onStep(iterationsDone);
      }
      if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
        wasInterrupted = true;
        break;
      }
    } while (currentResidual > targetResidual() &&
             static_cast<long int>(iterationsDone) <
               this->config.maxNrOfSteps &&
             net.nrOfSprings > 0);
  }

#ifndef NDEBUG
  net.validate(u);
#endif

  result.nrOfIterations = iterationsDone;
  result.residual = currentResidual;
  result.nrOfRelocations = totalRelocations;
  result.nrOfShifts = totalShifts;
  if (net.nrOfSprings == 0) {
    result.energy = 0.0;
  } else {
    const Eigen::VectorXd springVectors = net.evaluateSpringVectors(u, is2D);
    // consistent with the residual, and with the simulator's observables
    result.energy =
      detail::usesClampedContourLengths(
        &forceEvaluator, this->config.oneOverSpringPartitionUpperLimit)
        ? detail::computeClampedHookeanEnergy(
            net,
            springVectors,
            kappa,
            this->config.oneOverSpringPartitionUpperLimit)
        : forceEvaluator.evaluateNetworkEnergyAndGradient(
            net, springVectors, is2D, nullptr);
  }

  if (wasInterrupted) {
    result.exitReason = ExitReason::INTERRUPT;
    if (callbacks.cleanupInterrupt) {
      callbacks.cleanupInterrupt();
    }
  } else if (net.nrOfSprings == 0 || currentResidual <= targetResidual()) {
    result.exitReason = ExitReason::X_TOLERANCE;
  } else {
    result.exitReason = ExitReason::MAX_STEPS;
    if (this->config.nonConvergenceBehaviour ==
        NonConvergenceBehaviour::THROW) {
      std::ostringstream message;
      message << "Slip-link relaxation did not converge: force residual "
              << currentResidual << " exceeds " << targetResidual() << " after "
              << iterationsDone
              << " steps. Increase maxNrOfSteps or xtol, or set "
                 "nonConvergenceBehaviour to RETURN.";
      throw std::runtime_error(message.str());
    }
  }

  return result;
}

} // namespace pylimer_tools::sim::mehp
