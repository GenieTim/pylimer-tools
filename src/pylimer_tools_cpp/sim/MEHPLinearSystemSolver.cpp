#include "MEHPLinearSystemSolver.h"
#include "MEHPNetworkInternal.h"
#ifdef USE_METAL
#include "MetalForceBalanceSolver.h"
#endif
#include "../utils/AMGSolver.h"
#include "../utils/BlockJacobiCg.h"
#include "../utils/ExtraEigenSolvers.h"
#include "../utils/ExtraEigenTypes.h"
#include "../utils/GraphLaplacianUtils.h"
#include "../utils/SparseLDLTSolver.h"
#include "../utils/utilityMacros.h"
#include <Eigen/Dense>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>
#include <Eigen/SparseLU>
#include <Eigen/SparseQR>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace pylimer_tools::sim::mehp {

using detail::isEffectivelyZeroRhs;

namespace {

  /** @brief Throw if a (resolved) solver does not exist in this build. */
  void requireSupportedSolver(const SLESolver solver)
  {
    INVALIDARG_EXP_IFN(
      solver != SLESolver::DEFAULT && solver != SLESolver::AUTO &&
        std::ranges::find(allSLESolvers, solver) != allSLESolvers.end(),
      "Unsupported SLESolver enumerator.");
#ifndef USE_METAL
    RUNTIME_EXP_IFN(solver != SLESolver::METAL_CG,
                    "Metal acceleration is not enabled in this build.");
#endif
#ifndef __APPLE__
    INVALIDARG_EXP_IFN(solver != SLESolver::ACCELERATE_LLT &&
                         solver != SLESolver::ACCELERATE_LDLT,
                       std::string(SLESolverNames[solver]) +
                         " solver is only available on Apple platforms.");
#endif
  }

  /**
   * @brief Resolve DEFAULT and AUTO to a concrete solver.
   *
   * Jacobi-CG is the faster one for small networks. Its iteration count grows
   * with the length of chain-like structures (low conversion, entanglement
   * springs), while that of AMG-PCG hardly does. From a few 1e5 links on, the
   * latter is on par or considerably faster.
   */
  [[nodiscard]] SLESolver resolveEffectiveSLESolver(
    const MEHPLinearSolverConfig& cfg,
    const size_t nrOfLinks)
  {
    if (cfg.solver == SLESolver::DEFAULT || cfg.solver == SLESolver::AUTO) {
      return nrOfLinks >= cfg.autoAmgMinNrOfLinks
               ? SLESolver::AMG_PCG
               : SLESolver::CONJUGATE_GRADIENT;
    }
    return cfg.solver;
  }

  void zeroZDisplacementsIf2D(Eigen::VectorXd& u,
                              const size_t nrOfLinks,
                              const bool is2D)
  {
    if (!is2D || nrOfLinks == 0) {
      return;
    }
    u.reshaped(3, static_cast<Eigen::Index>(nrOfLinks)).row(2).setZero();
  }

  [[nodiscard]] double computeResidualNorm(
    const MEHPNetwork& net,
    const Eigen::VectorXd& u,
    const MEHPForceEvaluator& forceEvaluator,
    const bool is2D,
    Eigen::VectorXd& gradScratch,
    double* const outEnergy = nullptr)
  {
    if (net.nrOfLinks == 0 || net.nrOfSprings == 0) {
      if (outEnergy != nullptr) {
        *outEnergy = 0.0;
      }
      return 0.0;
    }
    gradScratch.resize(3 * static_cast<Eigen::Index>(net.nrOfLinks));
    const Eigen::VectorXd springVectors = net.evaluateSpringVectors(u, is2D);
    const double energy = forceEvaluator.evaluateNetworkEnergyAndGradient(
      net, springVectors, is2D, gradScratch.data());
    if (outEnergy != nullptr) {
      *outEnergy = energy;
    }
    return gradScratch.norm();
  }

  /**
   * @brief The periodic offsets which, added to the current differences of the
   * link positions, give the minimum image of the spring vectors.
   */
  [[nodiscard]] Eigen::VectorXd computeMinimumImageOffsets(
    const MEHPNetwork& net,
    const Eigen::VectorXd& u)
  {
    const Eigen::VectorXd positions = net.coordinates + u;
    const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
    Eigen::VectorXd offsets = net.springBoxOffset;
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nSprings > kMinSpringsForOpenMP)
#endif
    for (Eigen::Index s = 0; s < nSprings; ++s) {
      const Eigen::Index idxA = static_cast<Eigen::Index>(net.springIndexA[s]);
      const Eigen::Index idxB = static_cast<Eigen::Index>(net.springIndexB[s]);
      if (idxA >= 0 && idxB >= 0) {
        const Eigen::Vector3d distance = positions.segment<3>(3 * idxB) -
                                         positions.segment<3>(3 * idxA) +
                                         offsets.segment<3>(3 * s);
        offsets.segment<3>(3 * s) += net.box.getOffset(distance);
      }
    }
    return offsets;
  }

  /**
   * @brief Assemble the right-hand side of the force balance, see
   * `assembleLinearSystem`.
   */
  void assembleConstants(const MEHPNetwork& net,
                         const Eigen::VectorXd& springOffsets,
                         const double kappa,
                         const bool is2D,
                         Eigen::VectorXd& constants)
  {
    constants.setZero(3 * static_cast<Eigen::Index>(net.nrOfLinks));
    for (Eigen::Index s = 0; s < static_cast<Eigen::Index>(net.nrOfSprings);
         ++s) {
      const Eigen::Index idxA = static_cast<Eigen::Index>(net.springIndexA[s]);
      const Eigen::Index idxB = static_cast<Eigen::Index>(net.springIndexB[s]);
      if (idxA < 0 || idxB < 0 || idxA == idxB) {
        continue;
      }
      const Eigen::Vector3d force =
        springOffsets.segment<3>(3 * s) * (kappa / net.springContourLength[s]);
      constants.segment<3>(3 * idxA) += force;
      constants.segment<3>(3 * idxB) -= force;
    }
    if (is2D && net.nrOfLinks > 0) {
      constants.reshaped(3, static_cast<Eigen::Index>(net.nrOfLinks))
        .row(2)
        .setZero();
    }
  }

  /**
   * @brief Assemble the matrix L of the force balance `L * X = constants`, the
   * (positive semi-definite) graph Laplacian weighted with the spring
   * constants.
   */
  void assembleLinearSystem(const MEHPNetwork& net,
                            const double kappa,
                            std::vector<Eigen::Triplet<double>>& triplets,
                            Eigen::VectorXd& diagonal,
                            Eigen::SparseMatrix<double>& sysMatrix)
  {
    const Eigen::Index nLinks = static_cast<Eigen::Index>(net.nrOfLinks);
    triplets.clear();
    diagonal.resize(nLinks);
    diagonal.setZero();

    for (size_t springIdx = 0; springIdx < net.nrOfSprings; ++springIdx) {
      const Eigen::Index sIdx = static_cast<Eigen::Index>(springIdx);
      const int idxAInt = net.springIndexA[sIdx];
      const int idxBInt = net.springIndexB[sIdx];
      if (idxAInt < 0 || idxBInt < 0 || idxAInt == idxBInt) {
        continue;
      }
      const Eigen::Index idxA = static_cast<Eigen::Index>(idxAInt);
      const Eigen::Index idxB = static_cast<Eigen::Index>(idxBInt);
      const double multiplier = kappa / net.springContourLength[sIdx];

      triplets.emplace_back(idxAInt, idxBInt, -multiplier);
      triplets.emplace_back(idxBInt, idxAInt, -multiplier);
      diagonal[idxA] += multiplier;
      diagonal[idxB] += multiplier;
    }

    for (size_t linkIdx = 0; linkIdx < net.nrOfLinks; ++linkIdx) {
      const int linkIdxInt = static_cast<int>(linkIdx);
      triplets.emplace_back(
        linkIdxInt, linkIdxInt, diagonal[static_cast<Eigen::Index>(linkIdx)]);
    }

    sysMatrix.resize(nLinks, nLinks);
    if (triplets.empty()) {
      sysMatrix.setZero();
      return;
    }
    sysMatrix.setFromTriplets(triplets.begin(), triplets.end());
    sysMatrix.makeCompressed();
  }

  void applyInPlaceMatrixUpdates(
    Eigen::SparseMatrix<double>& sysMatrix,
    const std::vector<BrokenSpringInfo>& brokenUpdates)
  {
    for (const BrokenSpringInfo& bs : brokenUpdates) {
      const Eigen::Index idxA = static_cast<Eigen::Index>(bs.idxA);
      const Eigen::Index idxB = static_cast<Eigen::Index>(bs.idxB);
      sysMatrix.coeffRef(idxA, idxB) += bs.multiplier;
      sysMatrix.coeffRef(idxB, idxA) += bs.multiplier;
      sysMatrix.coeffRef(idxA, idxA) -= bs.multiplier;
      sysMatrix.coeffRef(idxB, idxB) -= bs.multiplier;
    }
  }

  [[nodiscard]] Eigen::MatrixX3d unpackVectorToMatrixX3(
    const Eigen::VectorXd& vec,
    const Eigen::Index nLinks)
  {
    if (nLinks == 0) {
      return Eigen::MatrixX3d(0, 3);
    }
    return vec.reshaped(3, nLinks).transpose();
  }

  [[nodiscard]] Eigen::VectorXd packMatrixX3ToCoordinates(
    Eigen::MatrixX3d& xMat,
    const Eigen::VectorXd& origCoords,
    const Eigen::Index nLinks,
    const bool is2D)
  {
    Eigen::VectorXd flat(3 * nLinks);
    if (nLinks == 0) {
      return flat;
    }
    flat.reshaped(3, nLinks) = xMat.transpose();
    if (is2D) {
      flat.reshaped(3, nLinks).row(2) = origCoords.reshaped(3, nLinks).row(2);
    }
    return flat;
  }

  [[noreturn]] void throwSolverFailure(const char* const action,
                                       const SLESolver effectiveSolverChoice,
                                       const Eigen::ComputationInfo info)
  {
    RUNTIME_EXP(std::string(action) + " with solver " +
                std::to_string(effectiveSolverChoice) + " (" +
                std::string(SLESolverNames[effectiveSolverChoice]) +
                "). Solver info: " + std::to_string(info));
  }

  /**
   * @brief Whether the solver has to know the connected components, and hence
   * requires the entries of removed springs to vanish exactly.
   */
  [[nodiscard]] bool requiresConnectedComponents(const SLESolver solver)
  {
    switch (solver) {
      case SLESolver::SIMPLICIAL_LLT:
      case SLESolver::SIMPLICIAL_LDLT:
      case SLESolver::SPARSE_LU:
      case SLESolver::SPARSE_QR:
      case SLESolver::ACCELERATE_LLT:
      case SLESolver::ACCELERATE_LDLT:
      case SLESolver::AMG_PCG:
        return true;
      default:
        return false;
    }
  }

  /**
   * @brief Make a graph Laplacian positive definite by attaching one node of
   * every connected component to the origin with an additional spring.
   *
   * The forces on a component balance, hence, these springs carry none in
   * equilibrium: they only select one of the equivalent translations.
   */
  void pinComponents(Eigen::SparseMatrix<double>& laplacian,
                     const std::vector<std::vector<size_t>>& components)
  {
    for (const std::vector<size_t>& component : components) {
      const Eigen::Index node = static_cast<Eigen::Index>(component.front());
      double& diagonalEntry = laplacian.coeffRef(node, node);
      diagonalEntry += diagonalEntry > 0.0 ? diagonalEntry : 1.0;
    }
  }

  /**
   * @brief Fix the (physically arbitrary) translation of every connected
   * component to the one Jacobi-preconditioned CG yields, such that the choice
   * of solver does not move any links.
   *
   * CG started from `initial` conserves the diagonal-weighted mean position of
   * each component and does not move links without springs.
   *
   * @param diag Diagonal of the graph Laplacian
   */
  void restoreJacobiCgTranslations(
    const Eigen::VectorXd& diag,
    const std::vector<std::vector<size_t>>& components,
    const Eigen::MatrixXd& initial,
    Eigen::MatrixXd& sol)
  {
    for (const std::vector<size_t>& component : components) {
      Eigen::RowVectorXd weightedShift = Eigen::RowVectorXd::Zero(sol.cols());
      double totalWeight = 0.0;
      for (const size_t node : component) {
        const Eigen::Index i = static_cast<Eigen::Index>(node);
        weightedShift += diag[i] * (initial.row(i) - sol.row(i));
        totalWeight += diag[i];
      }
      for (const size_t node : component) {
        const Eigen::Index i = static_cast<Eigen::Index>(node);
        if (totalWeight > 0.0) {
          sol.row(i) += weightedShift / totalWeight;
        } else {
          sol.row(i) = initial.row(i);
        }
      }
    }
  }

  [[nodiscard]] double computeZeroRhsTolerance(
    const Eigen::SparseMatrix<double>& sysMatrix,
    const Eigen::VectorXd& origCoords)
  {
    const Eigen::VectorXd diagonal = sysMatrix.diagonal();
    return detail::computeZeroRhsTolerance(
      detail::maxAbsCoeffOrZero(diagonal),
      detail::maxAbsCoeffOrZero(origCoords));
  }

  [[nodiscard]] Eigen::VectorXd makeZeroDisplacementCoordinates(
    const Eigen::VectorXd& origCoords,
    const Eigen::Index nLinks,
    const bool is2D)
  {
    Eigen::MatrixX3d zeros = Eigen::MatrixX3d::Zero(nLinks, 3);
    return packMatrixX3ToCoordinates(zeros, origCoords, nLinks, is2D);
  }

  template<typename SolverType>
  [[nodiscard]] Eigen::VectorXd solveDirectScalar(
    SolverType& solver,
    const Eigen::SparseMatrix<double>& sysMatrix,
    const Eigen::VectorXd& constants,
    const Eigen::VectorXd& initialSolution,
    const Eigen::VectorXd& origCoords,
    const Eigen::Index nLinks,
    const bool is2D,
    const SLESolver effectiveSolverChoice,
    ExitReason& exitReason)
  {
    // the Laplacian is singular; solve the equivalent positive definite system
    std::vector<std::vector<size_t>> components;
    pylimer_tools::utils::computeConnectedComponents(sysMatrix, components);
    Eigen::SparseMatrix<double> pinnedMatrix = sysMatrix;
    pinComponents(pinnedMatrix, components);

    solver.compute(pinnedMatrix);
    if (solver.info() != Eigen::Success) {
      throwSolverFailure("System matrix computation failed",
                         effectiveSolverChoice,
                         solver.info());
    }

    const int numCols = is2D ? 2 : 3;
    const Eigen::MatrixXd rhs =
      unpackVectorToMatrixX3(constants, nLinks).leftCols(numCols);
    Eigen::MatrixXd solCols = solver.solve(rhs);
    if (solver.info() != Eigen::Success) {
      throwSolverFailure(
        "System could not be solved", effectiveSolverChoice, solver.info());
    }
    restoreJacobiCgTranslations(
      sysMatrix.diagonal(),
      components,
      unpackVectorToMatrixX3(initialSolution, nLinks).leftCols(numCols),
      solCols);

    Eigen::MatrixX3d sol = Eigen::MatrixX3d::Zero(nLinks, 3);
    sol.leftCols(numCols) = solCols;
    exitReason = ExitReason::X_TOLERANCE;
    return packMatrixX3ToCoordinates(sol, origCoords, nLinks, is2D);
  }

  template<typename SolverType>
  [[nodiscard]] Eigen::VectorXd solveIterativeScalar(
    SolverType& solver,
    const Eigen::SparseMatrix<double>& sysMatrix,
    const Eigen::VectorXd& constants,
    const Eigen::VectorXd& origCoords,
    const Eigen::Index nLinks,
    const bool is2D,
    const double residualReduction,
    const int maxIterations,
    const SLESolver effectiveSolverChoice,
    size_t& iterationsDone,
    ExitReason& exitReason)
  {
    solver.setTolerance(residualReduction);
    solver.setMaxIterations(maxIterations);
    solver.compute(sysMatrix);
    if (solver.info() != Eigen::Success) {
      throwSolverFailure("System matrix computation failed",
                         effectiveSolverChoice,
                         solver.info());
    }

    const Eigen::MatrixX3d rhs = unpackVectorToMatrixX3(constants, nLinks);
    Eigen::MatrixX3d sol(nLinks, 3);
    const int numCols = is2D ? 2 : 3;
    bool anyNoConvergence = false;
    for (int col = 0; col < numCols; ++col) {
      sol.col(col) = solver.solve(rhs.col(col));
      if (solver.info() == Eigen::NoConvergence) {
        anyNoConvergence = true;
      } else if (solver.info() != Eigen::Success) {
        throwSolverFailure(
          "System could not be solved", effectiveSolverChoice, solver.info());
      }
      iterationsDone += static_cast<size_t>(solver.iterations());
    }

    exitReason =
      anyNoConvergence ? ExitReason::MAX_STEPS : ExitReason::X_TOLERANCE;
    return packMatrixX3ToCoordinates(sol, origCoords, nLinks, is2D);
  }

  template<typename SolveColumnFn>
  [[nodiscard]] Eigen::VectorXd solveGradientDescentScalar(
    SolveColumnFn&& solveColumn,
    const Eigen::VectorXd& constants,
    const Eigen::VectorXd& initialSolution,
    const Eigen::VectorXd& origCoords,
    const Eigen::Index nLinks,
    const bool is2D,
    const int maxIterations,
    size_t& iterationsDone,
    ExitReason& exitReason)
  {
    const Eigen::MatrixX3d rhs = unpackVectorToMatrixX3(constants, nLinks);
    Eigen::MatrixX3d sol(nLinks, 3);
    const int numCols = is2D ? 2 : 3;
    int maxColIterations = 0;
    for (int col = 0; col < numCols; ++col) {
      const Eigen::VectorXd initCol =
        initialSolution.reshaped(3, nLinks).row(col).transpose();
      int colIterations = 0;
      sol.col(col) = solveColumn(rhs.col(col), initCol, colIterations);
      maxColIterations = std::max(maxColIterations, colIterations);
      iterationsDone += static_cast<size_t>(colIterations);
    }

    exitReason = (maxColIterations >= maxIterations) ? ExitReason::MAX_STEPS
                                                     : ExitReason::X_TOLERANCE;
    return packMatrixX3ToCoordinates(sol, origCoords, nLinks, is2D);
  }

  void solveBicgstabFallback(const Eigen::SparseMatrix<double>& sysMatrix,
                             const Eigen::MatrixX3d& rhs,
                             Eigen::MatrixX3d& sol,
                             const int numCols,
                             const double targetTol,
                             const int maxIterations,
                             SLESolver& effectiveSolverChoice,
                             bool& cgFallbackTriggered,
                             size_t& iterationsDone,
                             bool& anyNoConvergence)
  {
    cgFallbackTriggered = true;
    effectiveSolverChoice = SLESolver::BICGSTAB;

    Eigen::BiCGSTAB<Eigen::SparseMatrix<double>,
                    Eigen::DiagonalPreconditioner<double>>
      bicgstabSolver;
    bicgstabSolver.setTolerance(targetTol);
    bicgstabSolver.setMaxIterations(maxIterations);
    bicgstabSolver.compute(sysMatrix);
    if (bicgstabSolver.info() != Eigen::Success) {
      throwSolverFailure(
        "System matrix computation failed for BiCGSTAB fallback",
        effectiveSolverChoice,
        bicgstabSolver.info());
    }

    anyNoConvergence = false;
    for (int col = 0; col < numCols; ++col) {
      const bool useGuess = sol.col(col).allFinite() && !sol.col(col).isZero();
      if (useGuess) {
        const Eigen::VectorXd xGuess =
          bicgstabSolver.solveWithGuess(rhs.col(col), sol.col(col));
        if (bicgstabSolver.info() == Eigen::Success) {
          sol.col(col) = xGuess;
        } else {
          sol.col(col) = bicgstabSolver.solve(rhs.col(col));
        }
      } else {
        sol.col(col) = bicgstabSolver.solve(rhs.col(col));
      }

      if (bicgstabSolver.info() == Eigen::NoConvergence) {
        const double rhsNorm = rhs.col(col).norm();
        const double colResidualNorm =
          (sysMatrix * sol.col(col) - rhs.col(col)).norm();
        const bool convergedByResidual =
          colResidualNorm <= targetTol * std::max(rhsNorm, 1.0);
        if (!convergedByResidual) {
          anyNoConvergence = true;
        }
      } else if (bicgstabSolver.info() != Eigen::Success) {
        throwSolverFailure("System could not be solved by BiCGSTAB fallback",
                           effectiveSolverChoice,
                           bicgstabSolver.info());
      }
      iterationsDone += static_cast<size_t>(bicgstabSolver.iterations());
    }
  }

  /**
   * @brief Whether the coordinates solve the linear system to the requested
   * tolerance, irrespective of how many iterations that took.
   */
  [[nodiscard]] bool solvesLinearSystem(
    const Eigen::SparseMatrix<double>& sysMatrix,
    const Eigen::VectorXd& constants,
    const Eigen::VectorXd& solution,
    const double tolerance,
    const bool is2D)
  {
    const Eigen::Index nLinks = sysMatrix.rows();
    const int numCols = is2D ? 2 : 3;
    const Eigen::MatrixX3d rhs = unpackVectorToMatrixX3(constants, nLinks);
    const Eigen::MatrixX3d sol = unpackVectorToMatrixX3(solution, nLinks);
    return (sysMatrix * sol.leftCols(numCols) - rhs.leftCols(numCols)).norm() <=
           tolerance * rhs.leftCols(numCols).norm();
  }

  [[nodiscard]] Eigen::VectorXd solveConjugateGradientWithFallback(
    const Eigen::SparseMatrix<double>& sysMatrix,
    const Eigen::VectorXd& constants,
    const Eigen::VectorXd& initialSolution,
    const Eigen::VectorXd& origCoords,
    const Eigen::Index nLinks,
    const bool is2D,
    const double zeroRhsTol,
    const double residualReduction,
    const int maxIterations,
    const int cgFallbackMaxIterations,
    SLESolver& effectiveSolverChoice,
    bool& cgFallbackTriggered,
    size_t& iterationsDone,
    ExitReason& exitReason)
  {
    const int numCols = is2D ? 2 : 3;
    const Eigen::MatrixX3d rhs = unpackVectorToMatrixX3(constants, nLinks);
    Eigen::MatrixX3d sol = unpackVectorToMatrixX3(initialSolution, nLinks);

    const double targetTol = residualReduction;
    const int cgMaxIters = (cgFallbackMaxIterations > 0)
                             ? std::min(maxIterations, cgFallbackMaxIterations)
                             : maxIterations;

    const pylimer_tools::utils::BlockCgResult cg =
      is2D ? pylimer_tools::utils::solveBlockJacobiCg<2>(
               sysMatrix, rhs, sol, targetTol, cgMaxIters, zeroRhsTol)
           : pylimer_tools::utils::solveBlockJacobiCg<3>(
               sysMatrix, rhs, sol, targetTol, cgMaxIters, zeroRhsTol);

    bool anyNoConvergence = !cg.allConverged;
    iterationsDone += cg.iterations;

    if (anyNoConvergence && cgFallbackMaxIterations > 0) {
      solveBicgstabFallback(sysMatrix,
                            rhs,
                            sol,
                            numCols,
                            targetTol,
                            maxIterations,
                            effectiveSolverChoice,
                            cgFallbackTriggered,
                            iterationsDone,
                            anyNoConvergence);
    }

    exitReason =
      anyNoConvergence ? ExitReason::MAX_STEPS : ExitReason::X_TOLERANCE;
    return packMatrixX3ToCoordinates(sol, origCoords, nLinks, is2D);
  }

  [[nodiscard]] Eigen::VectorXd solveAmgPcg(
    const Eigen::SparseMatrix<double>& sysMatrix,
    const Eigen::VectorXd& constants,
    const Eigen::VectorXd& initialSolution,
    const Eigen::VectorXd& origCoords,
    const Eigen::Index nLinks,
    const bool is2D,
    const double residualReduction,
    const int maxIterations,
    size_t& iterationsDone,
    ExitReason& exitReason)
  {
    const int numCols = is2D ? 2 : 3;
    const Eigen::MatrixXd rhs =
      unpackVectorToMatrixX3(constants, nLinks).leftCols(numCols);
    const Eigen::MatrixXd initCols =
      unpackVectorToMatrixX3(initialSolution, nLinks).leftCols(numCols);
    Eigen::MatrixXd solCols = initCols;

    pylimer_tools::utils::AMGSolver amgSolver;
    amgSolver.compute(sysMatrix);

    int amgIters = 0;
    const double tol = std::max(residualReduction, 1e-15);
    const bool converged =
      amgSolver.solve(rhs,
                      solCols,
                      tol,
                      maxIterations,
                      amgIters,
                      /*projectPerComponentZeroModes=*/true);

    std::vector<std::vector<size_t>> components;
    pylimer_tools::utils::computeConnectedComponents(sysMatrix, components);
    restoreJacobiCgTranslations(
      sysMatrix.diagonal(), components, initCols, solCols);

    iterationsDone += static_cast<size_t>(amgIters);
    exitReason = converged ? ExitReason::X_TOLERANCE : ExitReason::MAX_STEPS;

    Eigen::MatrixX3d sol = Eigen::MatrixX3d::Zero(nLinks, 3);
    sol.leftCols(numCols) = solCols;
    return packMatrixX3ToCoordinates(sol, origCoords, nLinks, is2D);
  }

#ifdef USE_METAL
  [[nodiscard]] SpringRelaxationData buildMetalSpringRelaxationData(
    const MEHPNetwork& net,
    const Eigen::VectorXd& activeSpringOffsets,
    const MEHPLinearSolverConfig& cfg,
    const bool is2D)
  {
    SpringRelaxationData springData;
    springData.springIndexA = net.springIndexA.data();
    springData.springIndexB = net.springIndexB.data();
    springData.springBoxOffset = activeSpringOffsets.data();
    springData.springContourLength = net.springContourLength.data();
    springData.numSprings = net.nrOfSprings;
    springData.breakingThreshold = cfg.springBreakingLength;
    springData.inactiveCutoff =
      (cfg.simplificationMode == StructureSimplificationMode::INACTIVE_ONLY ||
       cfg.simplificationMode == StructureSimplificationMode::INACTIVE_THEN_X2F)
        ? cfg.inactiveRemovalCutoff
        : 0.0;
    springData.is2D = is2D;
    springData.assumeBoxLargeEnough = net.assumeBoxLargeEnough;
    return springData;
  }
#endif

} // namespace

LinearSystemMEHPSolver::LinearSystemMEHPSolver(
  const MEHPLinearSolverConfig& solverConfig)
  : config(solverConfig)
{
}

const MEHPLinearSolverConfig&
LinearSystemMEHPSolver::getConfig() const
{
  return this->config;
}

void
LinearSystemMEHPSolver::setConfig(const MEHPLinearSolverConfig& newConfig)
{
  this->config = newConfig;
}

MEHPSolveResult
LinearSystemMEHPSolver::solve(MEHPNetwork& net,
                              Eigen::VectorXd& u,
                              const MEHPForceEvaluator& forceEvaluator,
                              const bool is2D,
                              const MEHPSolveCallbacks& callbacks) const
{
  INVALIDARG_EXP_IFN(
    forceEvaluator.isLinear(),
    "LinearSystemMEHPSolver requires a linear (Hookean) force evaluator.");
  INVALIDARG_EXP_IFN(this->config.slipMode == SlipMode::FIXED,
                     "LinearSystemMEHPSolver only supports SlipMode::FIXED.");
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(3 * net.nrOfLinks),
    "Displacement vector u size must match 3 * net.nrOfLinks.");
  INVALIDARG_EXP_IFN(
    this->config.simplificationMode !=
      StructureSimplificationMode::X1F_X2F_THEN_INACTIVE,
    "StructureSimplificationMode::X1F_X2F_THEN_INACTIVE is not implemented; "
    "use INACTIVE_THEN_X2F instead.");
  INVALIDARG_EXP_IFN(
    (this->config.inactiveRemovalCutoff > 0.0 &&
     std::isfinite(this->config.inactiveRemovalCutoff)) ||
      (this->config.simplificationMode !=
         StructureSimplificationMode::INACTIVE_ONLY &&
       this->config.simplificationMode !=
         StructureSimplificationMode::INACTIVE_THEN_X2F),
    "Removal cut-off must be finite and positive when inactive link "
    "simplification is enabled.");
  INVALIDARG_EXP_IFN(std::isfinite(this->config.residualReduction) &&
                       this->config.residualReduction >= 0.0,
                     "residualReduction must be finite and non-negative.");
  INVALIDARG_EXP_IFN(this->config.maxIterations > 0,
                     "maxIterations must be positive.");
  INVALIDARG_EXP_IFN(
    std::isfinite(this->config.gradientDescentLearningRate) &&
      this->config.gradientDescentLearningRate > 0.0,
    "gradientDescentLearningRate must be finite and positive.");

  const double kappa = forceEvaluator.getKappa();
  INVALIDARG_EXP_IFN(
    std::isfinite(kappa) && kappa >= 0.0,
    "Force evaluator spring constant kappa must be finite and non-negative.");

  net.validate(u);

  MEHPSolveResult result;
  SLESolver effectiveSolverChoice =
    resolveEffectiveSLESolver(this->config, net.nrOfLinks);
  result.effectiveSLESolver = effectiveSolverChoice;

  if (net.nrOfLinks == 0 || net.nrOfSprings == 0 || net.nrOfStrands == 0) {
    result.exitReason = ExitReason::X_TOLERANCE;
    result.energy = 0.0;
    result.residual = 0.0;
    return result;
  }

  if (this->config.simplificationMode !=
      StructureSimplificationMode::NO_SIMPLIFICATION) {
    net.assumeComplete = false;
  }

  Eigen::VectorXd gradScratch;
  if (kappa == 0.0) {
    zeroZDisplacementsIf2D(u, net.nrOfLinks, is2D);
    result.exitReason = ExitReason::X_TOLERANCE;
    result.residual = computeResidualNorm(
      net, u, forceEvaluator, is2D, gradScratch, &result.energy);
    return result;
  }

  requireSupportedSolver(effectiveSolverChoice);

#ifdef USE_METAL
  const bool isMetalSolver = (effectiveSolverChoice == SLESolver::METAL_CG);
  const double initialResidual =
    isMetalSolver
      ? computeResidualNorm(net, u, forceEvaluator, is2D, gradScratch)
      : 0.0;
#endif

  Eigen::VectorXd initialSolution(static_cast<Eigen::Index>(3 * net.nrOfLinks));
  if (u.isZero()) {
    initialSolution.setZero();
  } else {
    initialSolution = net.coordinates + u;
  }

  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(net.nrOfLinks + net.nrOfSprings * 2);
  Eigen::VectorXd constants(static_cast<Eigen::Index>(net.nrOfLinks * 3));
  Eigen::VectorXd diagonal(static_cast<Eigen::Index>(net.nrOfLinks));
  Eigen::SparseMatrix<double> sysMatrix;

  bool matrixNeedsRebuild = true;
  size_t totalSpringsAtLastRebuild = net.nrOfSprings;
  size_t cumulativeBrokenSinceRebuild = 0;
  bool wasInterrupted = false;
  size_t iterationsDone = 0;

  // With the minimum-image convention, the solution can move springs to another
  // periodic image, for which the forces do not balance. Solving again with the
  // new images lowers the energy every time, hence ends in an equilibrium.
  constexpr size_t maxNrOfImageUpdates = 1000;
  const double offsetTolerance = 1e-6 * std::cbrt(net.box.getVolume());
  size_t nrOfImageUpdates = 0;
  bool imagesChanged = false;
  Eigen::VectorXd springOffsets;

  // returns whether to stop
  const auto reportStep = [&]() -> bool {
    if (callbacks.onStep) {
      callbacks.onStep(iterationsDone);
    }
    wasInterrupted = callbacks.shouldInterrupt && callbacks.shouldInterrupt();
    return wasInterrupted;
  };

  size_t nRemovedInIteration = 0;
  do {
    nRemovedInIteration = 0;
    if (!imagesChanged) {
      springOffsets = net.assumeBoxLargeEnough
                        ? computeMinimumImageOffsets(net, u)
                        : net.springBoxOffset;
    }
    imagesChanged = false;

    if (matrixNeedsRebuild) {
      assembleLinearSystem(net, kappa, triplets, diagonal, sysMatrix);
      if (triplets.empty()) {
        break;
      }
      matrixNeedsRebuild = false;
      totalSpringsAtLastRebuild = net.nrOfSprings;
      cumulativeBrokenSinceRebuild = 0;
    }

    if (sysMatrix.nonZeros() == 0) {
      break;
    }

    assembleConstants(net, springOffsets, kappa, is2D, constants);

    assert(pylimer_tools::utils::isSymmetricSparseMatrix(sysMatrix));

    const Eigen::Index nLinks = static_cast<Eigen::Index>(net.nrOfLinks);
    Eigen::VectorXd finalCoordinates;
    bool interruptRequested = false;

#ifdef USE_METAL
    bool hasMetalSpringEval = false;
    uint32_t metalTotalFlagged = 0;
#endif

    const auto stopIfInterrupted =
      [&callbacks, &interruptRequested](int, const Eigen::VectorXd&) -> bool {
      if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
        interruptRequested = true;
        return true;
      }
      return false;
    };
    const auto solveDirect = [&](auto& solver) -> Eigen::VectorXd {
      return solveDirectScalar(solver,
                               sysMatrix,
                               constants,
                               initialSolution,
                               net.coordinates,
                               nLinks,
                               is2D,
                               effectiveSolverChoice,
                               result.exitReason);
    };
    const double zeroRhsTol =
      computeZeroRhsTolerance(sysMatrix, net.coordinates);
    if (isEffectivelyZeroRhs(constants, zeroRhsTol)) {
      result.exitReason = ExitReason::X_TOLERANCE;
      finalCoordinates =
        makeZeroDisplacementCoordinates(net.coordinates, nLinks, is2D);
    } else {
      switch (effectiveSolverChoice) {
        case SLESolver::CONJUGATE_GRADIENT:
        case SLESolver::CONJUGATE_GRADIENT_DIAGONALIZED: {
          finalCoordinates = solveConjugateGradientWithFallback(
            sysMatrix,
            constants,
            initialSolution,
            net.coordinates,
            nLinks,
            is2D,
            zeroRhsTol,
            this->config.residualReduction,
            this->config.maxIterations,
            this->config.cgFallbackMaxIterations,
            effectiveSolverChoice,
            result.cgFallbackTriggered,
            iterationsDone,
            result.exitReason);
          break;
        }
        case SLESolver::CONJUGATE_GRADIENT_IDENTITY: {
          Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                                   Eigen::Lower | Eigen::Upper,
                                   Eigen::IdentityPreconditioner>
            solver;
          finalCoordinates =
            solveIterativeScalar(solver,
                                 sysMatrix,
                                 constants,
                                 net.coordinates,
                                 nLinks,
                                 is2D,
                                 this->config.residualReduction,
                                 this->config.maxIterations,
                                 effectiveSolverChoice,
                                 iterationsDone,
                                 result.exitReason);
          break;
        }
        case SLESolver::CONJUGATE_GRADIENT_INCOMPLETE_CHOLESKY: {
          Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                                   Eigen::Lower | Eigen::Upper,
                                   Eigen::IncompleteCholesky<double>>
            solver;
          finalCoordinates =
            solveIterativeScalar(solver,
                                 sysMatrix,
                                 constants,
                                 net.coordinates,
                                 nLinks,
                                 is2D,
                                 this->config.residualReduction,
                                 this->config.maxIterations,
                                 effectiveSolverChoice,
                                 iterationsDone,
                                 result.exitReason);
          break;
        }
        case SLESolver::LEAST_SQUARES_CONJUGATE_GRADIENT:
        case SLESolver::LEAST_SQUARES_CONJUGATE_GRADIENT_DIAGONALIZED: {
          Eigen::LeastSquaresConjugateGradient<
            Eigen::SparseMatrix<double>,
            Eigen::LeastSquareDiagonalPreconditioner<double>>
            solver;
          finalCoordinates =
            solveIterativeScalar(solver,
                                 sysMatrix,
                                 constants,
                                 net.coordinates,
                                 nLinks,
                                 is2D,
                                 this->config.residualReduction,
                                 this->config.maxIterations,
                                 effectiveSolverChoice,
                                 iterationsDone,
                                 result.exitReason);
          break;
        }
        case SLESolver::LEAST_SQUARES_CONJUGATE_GRADIENT_IDENTITY: {
          Eigen::LeastSquaresConjugateGradient<Eigen::SparseMatrix<double>,
                                               Eigen::IdentityPreconditioner>
            solver;
          finalCoordinates =
            solveIterativeScalar(solver,
                                 sysMatrix,
                                 constants,
                                 net.coordinates,
                                 nLinks,
                                 is2D,
                                 this->config.residualReduction,
                                 this->config.maxIterations,
                                 effectiveSolverChoice,
                                 iterationsDone,
                                 result.exitReason);
          break;
        }
        case SLESolver::BICGSTAB:
        case SLESolver::BICGSTAB_DIAGONALIZED: {
          Eigen::BiCGSTAB<Eigen::SparseMatrix<double>,
                          Eigen::DiagonalPreconditioner<double>>
            solver;
          finalCoordinates =
            solveIterativeScalar(solver,
                                 sysMatrix,
                                 constants,
                                 net.coordinates,
                                 nLinks,
                                 is2D,
                                 this->config.residualReduction,
                                 this->config.maxIterations,
                                 effectiveSolverChoice,
                                 iterationsDone,
                                 result.exitReason);
          break;
        }
        case SLESolver::BICGSTAB_IDENTITY: {
          Eigen::BiCGSTAB<Eigen::SparseMatrix<double>,
                          Eigen::IdentityPreconditioner>
            solver;
          finalCoordinates =
            solveIterativeScalar(solver,
                                 sysMatrix,
                                 constants,
                                 net.coordinates,
                                 nLinks,
                                 is2D,
                                 this->config.residualReduction,
                                 this->config.maxIterations,
                                 effectiveSolverChoice,
                                 iterationsDone,
                                 result.exitReason);
          break;
        }
        case SLESolver::BICGSTAB_INCOMPLETE_LU: {
          Eigen::BiCGSTAB<Eigen::SparseMatrix<double>,
                          Eigen::IncompleteLUT<double>>
            solver;
          finalCoordinates =
            solveIterativeScalar(solver,
                                 sysMatrix,
                                 constants,
                                 net.coordinates,
                                 nLinks,
                                 is2D,
                                 this->config.residualReduction,
                                 this->config.maxIterations,
                                 effectiveSolverChoice,
                                 iterationsDone,
                                 result.exitReason);
          break;
        }
        case SLESolver::GRADIENT_DESCENT: {
          finalCoordinates = solveGradientDescentScalar(
            [&](const Eigen::VectorXd& bCol,
                const Eigen::VectorXd& initCol,
                int& colIterations) {
              return pylimer_tools::utils::gradientDescent(
                sysMatrix,
                bCol,
                this->config.residualReduction,
                this->config.maxIterations,
                colIterations,
                initCol,
                -1.0,
                stopIfInterrupted);
            },
            constants,
            initialSolution,
            net.coordinates,
            nLinks,
            is2D,
            this->config.maxIterations,
            iterationsDone,
            result.exitReason);
          break;
        }
        case SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_SHORT:
        case SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_LONG: {
          const bool shortAlpha =
            (effectiveSolverChoice ==
             SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_SHORT);
          finalCoordinates = solveGradientDescentScalar(
            [&](const Eigen::VectorXd& bCol,
                const Eigen::VectorXd& initCol,
                int& colIterations) {
              return pylimer_tools::utils::gradientDescentBarzilaiBorwein(
                sysMatrix,
                bCol,
                this->config.gradientDescentLearningRate,
                this->config.residualReduction,
                this->config.maxIterations,
                colIterations,
                shortAlpha,
                initCol,
                -1.0,
                stopIfInterrupted);
            },
            constants,
            initialSolution,
            net.coordinates,
            nLinks,
            is2D,
            this->config.maxIterations,
            iterationsDone,
            result.exitReason);
          break;
        }
        case SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_MOMENTUM: {
          finalCoordinates = solveGradientDescentScalar(
            [&](const Eigen::VectorXd& bCol,
                const Eigen::VectorXd& initCol,
                int& colIterations) {
              return pylimer_tools::utils::
                gradientDescentHeavyBallBarzilaiBorwein(
                  sysMatrix,
                  bCol,
                  this->config.gradientDescentLearningRate,
                  this->config.residualReduction,
                  this->config.maxIterations,
                  colIterations,
                  initCol,
                  -1.0,
                  stopIfInterrupted);
            },
            constants,
            initialSolution,
            net.coordinates,
            nLinks,
            is2D,
            this->config.maxIterations,
            iterationsDone,
            result.exitReason);
          break;
        }
        case SLESolver::SIMPLICIAL_LLT: {
          Eigen::SimplicialLLT<Eigen::SparseMatrix<double>> solver;
          finalCoordinates = solveDirect(solver);
          break;
        }
        case SLESolver::SIMPLICIAL_LDLT: {
          Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;
          finalCoordinates = solveDirect(solver);
          break;
        }
        case SLESolver::SPARSE_LU: {
          Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
          finalCoordinates = solveDirect(solver);
          break;
        }
        case SLESolver::SPARSE_QR: {
          Eigen::SparseQR<Eigen::SparseMatrix<double>,
                          Eigen::COLAMDOrdering<int>>
            solver;
          finalCoordinates = solveDirect(solver);
          break;
        }
#ifdef __APPLE__
        case SLESolver::ACCELERATE_LLT:
        case SLESolver::ACCELERATE_LDLT: {
          pylimer_tools::utils::SparseLDLTSolver solver(
            effectiveSolverChoice == SLESolver::ACCELERATE_LLT
              ? pylimer_tools::utils::SparseLDLTBackend::ACCELERATE_LLT
              : pylimer_tools::utils::SparseLDLTBackend::PLATFORM_DEFAULT);
          finalCoordinates = solveDirect(solver);
          break;
        }
#endif
        case SLESolver::AMG_PCG: {
          finalCoordinates = solveAmgPcg(sysMatrix,
                                         constants,
                                         initialSolution,
                                         net.coordinates,
                                         nLinks,
                                         is2D,
                                         this->config.residualReduction,
                                         this->config.maxIterations,
                                         iterationsDone,
                                         result.exitReason);
          break;
        }
#ifdef USE_METAL
        case SLESolver::METAL_CG: {
          const SpringRelaxationData springData =
            buildMetalSpringRelaxationData(
              net, springOffsets, this->config, is2D);
          const GpuRelaxationStepResult stepResult =
            runGpuRelaxationStep(sysMatrix,
                                 constants,
                                 this->config.residualReduction,
                                 this->config.maxIterations,
                                 springData,
                                 initialSolution,
                                 /*projectZeroModes=*/true,
                                 /*useJacobi=*/true,
                                 /*pinnedNode=*/-1,
                                 /*enableCpuFallback=*/true);

          iterationsDone += static_cast<size_t>(stepResult.solverIterations);
          result.exitReason = stepResult.converged ? ExitReason::X_TOLERANCE
                                                   : ExitReason::MAX_STEPS;
          hasMetalSpringEval = true;
          metalTotalFlagged = stepResult.totalFlagged;
          finalCoordinates = stepResult.solutionCoordinates;
          break;
        }
#endif
        default:
          throw std::invalid_argument("Unsupported SLESolver enumerator.");
      }
    }

    u = finalCoordinates - net.coordinates;
    zeroZDisplacementsIf2D(u, net.nrOfLinks, is2D);

    // some solvers only report the number of iterations, which can reach the
    // limit even though the last one (or a fallback) solved the system
    if (result.exitReason == ExitReason::MAX_STEPS && !interruptRequested &&
        solvesLinearSystem(sysMatrix,
                           constants,
                           finalCoordinates,
                           this->config.residualReduction,
                           is2D)) {
      result.exitReason = ExitReason::X_TOLERANCE;
    }

    if (result.exitReason == ExitReason::MAX_STEPS && !interruptRequested &&
        this->config.nonConvergenceBehaviour ==
          NonConvergenceBehaviour::THROW) {
      throw std::runtime_error(
        "Linear solver " + std::string(SLESolverNames[effectiveSolverChoice]) +
        " did not converge within " +
        std::to_string(this->config.maxIterations) +
        " iterations. Increase maxIterations or residualReduction, use another "
        "solver, or set nonConvergenceBehaviour to RETURN.");
    }

    iterationsDone += 1;

    if (interruptRequested) {
      wasInterrupted = true;
      if (callbacks.onStep) {
        callbacks.onStep(iterationsDone);
      }
      break;
    }

    // solving again would exceed the limit of the iterations
    if (net.assumeBoxLargeEnough &&
        result.exitReason != ExitReason::MAX_STEPS) {
      Eigen::VectorXd newOffsets = computeMinimumImageOffsets(net, u);
      imagesChanged = (newOffsets - springOffsets).lpNorm<Eigen::Infinity>() >
                      offsetTolerance;
      springOffsets = std::move(newOffsets);
    }
    if (imagesChanged) {
      if (nrOfImageUpdates >= maxNrOfImageUpdates) {
        result.exitReason = ExitReason::MAX_STEPS;
        RUNTIME_EXP_IFN(
          this->config.nonConvergenceBehaviour !=
            NonConvergenceBehaviour::THROW,
          "The periodic images of the springs did not converge. Set "
          "assumeBoxLargeEnough to false, use another solver, or set "
          "nonConvergenceBehaviour to RETURN.");
        break;
      }
      ++nrOfImageUpdates;
      initialSolution = net.coordinates + u;
      if (reportStep()) {
        break;
      }
      continue;
    }

#ifdef USE_METAL
    if (isMetalSolver && hasMetalSpringEval && metalTotalFlagged == 0 &&
        !net.assumeBoxLargeEnough &&
        this->config.simplificationMode ==
          StructureSimplificationMode::NO_SIMPLIFICATION) {
      const double currentResidual =
        computeResidualNorm(net, u, forceEvaluator, is2D, gradScratch);
      if (currentResidual <= initialResidual * this->config.residualReduction) {
        reportStep();
        break;
      }
    }
#endif

    if (this->config.simplificationMode ==
        StructureSimplificationMode::NO_SIMPLIFICATION) {
      if (this->config.springBreakingLength > 0.0) {
        size_t nBrokenStrands = 0;
        const std::vector<size_t> brokenSpringIndices =
          net.findTooLongStrandSprings(
            u, this->config.springBreakingLength, is2D, &nBrokenStrands);
        nRemovedInIteration += nBrokenStrands;
        if (!brokenSpringIndices.empty()) {
          net.recordStrandBreaking(brokenSpringIndices);
          const std::vector<BrokenSpringInfo> brokenUpdates =
            net.removeSpringsAndCollectMatrixUpdates(brokenSpringIndices,
                                                     kappa);
          if (!brokenUpdates.empty()) {
            cumulativeBrokenSinceRebuild += brokenUpdates.size();
            // round-off of the in-place updates could hide that the network
            // fell apart
            matrixNeedsRebuild =
              requiresConnectedComponents(effectiveSolverChoice) ||
              (this->config.inPlaceRebuildThreshold >= 0.0 &&
               totalSpringsAtLastRebuild > 0 &&
               (static_cast<double>(cumulativeBrokenSinceRebuild) /
                static_cast<double>(totalSpringsAtLastRebuild)) >=
                 this->config.inPlaceRebuildThreshold);
            if (!matrixNeedsRebuild) {
              applyInPlaceMatrixUpdates(sysMatrix, brokenUpdates);
            }
          }
        }
      }
    } else {
      nRemovedInIteration = net.simplify(u,
                                         this->config.simplificationMode,
                                         this->config.inactiveRemovalCutoff,
                                         is2D,
                                         this->config.springBreakingLength);
      if (nRemovedInIteration > 0) {
        net.validate(u);
        matrixNeedsRebuild = true;
      }
    }

    initialSolution = net.coordinates + u;

    if (reportStep()) {
      break;
    }
  } while (net.nrOfStrands > 0 && (nRemovedInIteration > 0 || imagesChanged));

  net.validate(u);

  result.effectiveSLESolver = effectiveSolverChoice;
  result.nrOfIterations = iterationsDone;

  if (wasInterrupted) {
    result.exitReason = ExitReason::INTERRUPT;
    if (callbacks.cleanupInterrupt) {
      callbacks.cleanupInterrupt();
    }
  } else if (result.exitReason == ExitReason::UNSET) {
    result.exitReason = ExitReason::X_TOLERANCE;
  }

  result.residual = computeResidualNorm(
    net, u, forceEvaluator, is2D, gradScratch, &result.energy);

  return result;
}

} // namespace pylimer_tools::sim::mehp
