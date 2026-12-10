#ifdef __APPLE__
// Avoid header symbol conflict between Eigen's lapacke.h and Apple Accelerate.h
#undef EIGEN_USE_LAPACKE
#endif
#include "MEHPLinearSystemSolver.h"
#ifdef USE_METAL
#include "MetalForceBalanceSolver.h"
#endif
#include "../utils/AMGSolver.h"
#include "../utils/ExtraEigenSolvers.h"
#include "../utils/ExtraEigenTypes.h"
#include "../utils/utilityMacros.h"
#include <Eigen/Dense>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>
#include <Eigen/SparseLU>
#include <Eigen/SparseQR>
#ifdef __APPLE__
#include <Eigen/AccelerateSupport>
#endif
#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace pylimer_tools::sim::mehp {

namespace {

  [[nodiscard]] SLESolver resolveEffectiveSLESolver(
    const SLESolver solverChoice)
  {
    if (solverChoice == SLESolver::DEFAULT || solverChoice == SLESolver::AUTO) {
      return SLESolver::CONJUGATE_GRADIENT;
    }
    return solverChoice;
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

  void assembleLinearSystem(const MEHPNetwork& net,
                            const double kappa,
                            const bool is2D,
                            std::vector<Eigen::Triplet<double>>& triplets,
                            Eigen::VectorXd& diagonal,
                            Eigen::SparseMatrix<double>& sysMatrix,
                            Eigen::VectorXd& constants)
  {
    const Eigen::Index nLinks = static_cast<Eigen::Index>(net.nrOfLinks);
    triplets.clear();
    constants.resize(3 * nLinks);
    constants.setZero();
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

      triplets.emplace_back(idxAInt, idxBInt, multiplier);
      triplets.emplace_back(idxBInt, idxAInt, multiplier);
      diagonal[idxA] -= multiplier;
      diagonal[idxB] -= multiplier;

      const Eigen::Vector3d offset = net.springBoxOffset.segment<3>(3 * sIdx);
      constants.segment<3>(3 * idxA) -= offset * multiplier;
      constants.segment<3>(3 * idxB) += offset * multiplier;
    }

    if (is2D && nLinks > 0) {
      constants.reshaped(3, nLinks).row(2).setZero();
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
      sysMatrix.coeffRef(idxA, idxB) -= bs.multiplier;
      sysMatrix.coeffRef(idxB, idxA) -= bs.multiplier;
      sysMatrix.coeffRef(idxA, idxA) += bs.multiplier;
      sysMatrix.coeffRef(idxB, idxB) += bs.multiplier;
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
                SLESolverNames[effectiveSolverChoice] +
                "). Solver info: " + std::to_string(info));
  }

  template<typename SolverType>
  [[nodiscard]] Eigen::VectorXd solveDirectScalar(
    SolverType& solver,
    const Eigen::SparseMatrix<double>& sysMatrix,
    const Eigen::VectorXd& constants,
    const Eigen::VectorXd& origCoords,
    const Eigen::Index nLinks,
    const bool is2D,
    const SLESolver effectiveSolverChoice,
    ExitReason& exitReason)
  {
    if (constants.isZero(1e-9)) {
      exitReason = ExitReason::X_TOLERANCE;
      return Eigen::VectorXd::Zero(constants.size());
    }

    solver.compute(sysMatrix);
    if (solver.info() != Eigen::Success) {
      throwSolverFailure("System matrix computation failed",
                         effectiveSolverChoice,
                         solver.info());
    }

    const Eigen::MatrixX3d rhs = unpackVectorToMatrixX3(constants, nLinks);
    Eigen::MatrixX3d sol(nLinks, 3);
    if (is2D) {
      sol.leftCols<2>().noalias() = solver.solve(rhs.leftCols<2>());
      if (solver.info() != Eigen::Success) {
        throwSolverFailure(
          "System could not be solved", effectiveSolverChoice, solver.info());
      }
    } else {
      sol = solver.solve(rhs);
      if (solver.info() != Eigen::Success) {
        throwSolverFailure(
          "System could not be solved", effectiveSolverChoice, solver.info());
      }
    }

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
    if (constants.isZero(1e-9)) {
      exitReason = ExitReason::X_TOLERANCE;
      return Eigen::VectorXd::Zero(constants.size());
    }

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
    if (constants.isZero(1e-9)) {
      exitReason = ExitReason::X_TOLERANCE;
      return Eigen::VectorXd::Zero(constants.size());
    }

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

  [[nodiscard]] Eigen::VectorXd solveConjugateGradientWithFallback(
    const Eigen::SparseMatrix<double>& sysMatrix,
    const Eigen::VectorXd& constants,
    const Eigen::VectorXd& initialSolution,
    const Eigen::VectorXd& origCoords,
    const Eigen::Index nLinks,
    const bool is2D,
    const double residualReduction,
    const int maxIterations,
    const int cgFallbackMaxIterations,
    SLESolver& effectiveSolverChoice,
    bool& cgFallbackTriggered,
    size_t& iterationsDone,
    ExitReason& exitReason)
  {
    if (constants.isZero(1e-9)) {
      exitReason = ExitReason::X_TOLERANCE;
      return Eigen::VectorXd::Zero(constants.size());
    }

    Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                             Eigen::Lower | Eigen::Upper,
                             Eigen::DiagonalPreconditioner<double>>
      cgSolver;
    const double targetTol = residualReduction;
    cgSolver.setTolerance(targetTol);
    const int cgMaxIters = (cgFallbackMaxIterations > 0)
                             ? std::min(maxIterations, cgFallbackMaxIterations)
                             : maxIterations;
    cgSolver.setMaxIterations(cgMaxIters);

    bool fallbackNeeded = false;
    cgSolver.compute(sysMatrix);
    if (cgSolver.info() != Eigen::Success) {
      if (cgFallbackMaxIterations > 0) {
        fallbackNeeded = true;
      } else {
        throwSolverFailure("System matrix computation failed",
                           effectiveSolverChoice,
                           cgSolver.info());
      }
    }

    const Eigen::MatrixX3d rhs = unpackVectorToMatrixX3(constants, nLinks);
    Eigen::MatrixX3d sol = unpackVectorToMatrixX3(initialSolution, nLinks);
    const int numCols = is2D ? 2 : 3;
    bool anyNoConvergence = false;

    if (!fallbackNeeded) {
      for (int col = 0; col < numCols; ++col) {
        const bool useGuess =
          sol.col(col).allFinite() && !sol.col(col).isZero();
        if (useGuess) {
          sol.col(col) = cgSolver.solveWithGuess(rhs.col(col), sol.col(col));
        } else {
          sol.col(col) = cgSolver.solve(rhs.col(col));
        }
        if (cgFallbackMaxIterations > 0 &&
            (cgSolver.info() != Eigen::Success ||
             (cgSolver.iterations() >= cgMaxIters &&
              cgSolver.error() > targetTol))) {
          iterationsDone += static_cast<size_t>(cgSolver.iterations());
          fallbackNeeded = true;
          break;
        }
        if (cgSolver.info() == Eigen::NoConvergence) {
          anyNoConvergence = true;
        } else if (cgSolver.info() != Eigen::Success) {
          throwSolverFailure("System could not be solved",
                             effectiveSolverChoice,
                             cgSolver.info());
        }
        iterationsDone += static_cast<size_t>(cgSolver.iterations());
      }
    }

    if (fallbackNeeded) {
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

  using RowMajorSparseMatrix = Eigen::SparseMatrix<double, Eigen::RowMajor>;
  using DenseRowMatrix =
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

  void fusedSpmmRowMajor(const RowMajorSparseMatrix& A,
                         const DenseRowMatrix& X,
                         DenseRowMatrix& Y,
                         const DenseRowMatrix* const subtractFromB = nullptr)
  {
    const Eigen::Index rows = A.rows();
    const Eigen::Index cols = X.cols();
    const RowMajorSparseMatrix::StorageIndex* const outerPtr =
      A.outerIndexPtr();
    const RowMajorSparseMatrix::StorageIndex* const innerPtr =
      A.innerIndexPtr();
    const double* const valPtr = A.valuePtr();

    if (cols == 3) {
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (rows > 512)
#endif
      for (Eigen::Index i = 0; i < rows; ++i) {
        double s0 = 0.0;
        double s1 = 0.0;
        double s2 = 0.0;
        const RowMajorSparseMatrix::StorageIndex end = outerPtr[i + 1];
        for (RowMajorSparseMatrix::StorageIndex idx = outerPtr[i]; idx < end;
             ++idx) {
          const Eigen::Index j = static_cast<Eigen::Index>(innerPtr[idx]);
          const double v = valPtr[idx];
          s0 += v * X(j, 0);
          s1 += v * X(j, 1);
          s2 += v * X(j, 2);
        }
        if (subtractFromB != nullptr) {
          Y(i, 0) = (*subtractFromB)(i, 0) - s0;
          Y(i, 1) = (*subtractFromB)(i, 1) - s1;
          Y(i, 2) = (*subtractFromB)(i, 2) - s2;
        } else {
          Y(i, 0) = s0;
          Y(i, 1) = s1;
          Y(i, 2) = s2;
        }
      }
    } else if (cols == 2) {
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (rows > 512)
#endif
      for (Eigen::Index i = 0; i < rows; ++i) {
        double s0 = 0.0;
        double s1 = 0.0;
        const RowMajorSparseMatrix::StorageIndex end = outerPtr[i + 1];
        for (RowMajorSparseMatrix::StorageIndex idx = outerPtr[i]; idx < end;
             ++idx) {
          const Eigen::Index j = static_cast<Eigen::Index>(innerPtr[idx]);
          const double v = valPtr[idx];
          s0 += v * X(j, 0);
          s1 += v * X(j, 1);
        }
        if (subtractFromB != nullptr) {
          Y(i, 0) = (*subtractFromB)(i, 0) - s0;
          Y(i, 1) = (*subtractFromB)(i, 1) - s1;
        } else {
          Y(i, 0) = s0;
          Y(i, 1) = s1;
        }
      }
    } else {
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (rows > 512)
#endif
      for (Eigen::Index i = 0; i < rows; ++i) {
        for (Eigen::Index c = 0; c < cols; ++c) {
          Y(i, c) = (subtractFromB != nullptr) ? (*subtractFromB)(i, c) : 0.0;
        }
        const RowMajorSparseMatrix::StorageIndex end = outerPtr[i + 1];
        for (RowMajorSparseMatrix::StorageIndex idx = outerPtr[i]; idx < end;
             ++idx) {
          const Eigen::Index j = static_cast<Eigen::Index>(innerPtr[idx]);
          const double v = valPtr[idx];
          for (Eigen::Index c = 0; c < cols; ++c) {
            if (subtractFromB != nullptr) {
              Y(i, c) -= v * X(j, c);
            } else {
              Y(i, c) += v * X(j, c);
            }
          }
        }
      }
    }
  }

  [[nodiscard]] Eigen::VectorXd solveBlockConjugateGradientWithFallback(
    const Eigen::SparseMatrix<double>& sysMatrix,
    const Eigen::VectorXd& constants,
    const Eigen::VectorXd& initialSolution,
    const Eigen::VectorXd& origCoords,
    const Eigen::Index nLinks,
    const bool is2D,
    const double residualReduction,
    const int maxIterations,
    const int cgFallbackMaxIterations,
    SLESolver& effectiveSolverChoice,
    bool& cgFallbackTriggered,
    size_t& iterationsDone,
    ExitReason& exitReason)
  {
    if (constants.isZero(1e-9)) {
      exitReason = ExitReason::X_TOLERANCE;
      return Eigen::VectorXd::Zero(constants.size());
    }

    const int numCols = is2D ? 2 : 3;
    const Eigen::MatrixX3d rawRhs = unpackVectorToMatrixX3(constants, nLinks);
    const Eigen::MatrixX3d rawInit =
      unpackVectorToMatrixX3(initialSolution, nLinks);

    // assembleLinearSystem produces -L * X = constants; negate to SPSD +L * X
    // = -constants.
    RowMajorSparseMatrix posA = -sysMatrix;
    posA.makeCompressed();

    DenseRowMatrix B = -rawRhs.leftCols(numCols);
    DenseRowMatrix X = rawInit.leftCols(numCols);

    std::vector<double> invDiag(static_cast<size_t>(nLinks), 0.0);
    std::vector<bool> isIsolated(static_cast<size_t>(nLinks), true);
    double maxDiag = 0.0;
    const RowMajorSparseMatrix::StorageIndex* const outerPtr =
      posA.outerIndexPtr();
    const RowMajorSparseMatrix::StorageIndex* const innerPtr =
      posA.innerIndexPtr();
    const double* const valPtr = posA.valuePtr();

    std::vector<double> diag(static_cast<size_t>(nLinks), 0.0);
    for (Eigen::Index i = 0; i < nLinks; ++i) {
      double d = 0.0;
      const RowMajorSparseMatrix::StorageIndex end = outerPtr[i + 1];
      for (RowMajorSparseMatrix::StorageIndex idx = outerPtr[i]; idx < end;
           ++idx) {
        if (innerPtr[idx] == i) {
          d += valPtr[idx];
        }
      }
      diag[static_cast<size_t>(i)] = d;
      if (d > maxDiag) {
        maxDiag = d;
      }
    }

    bool matrixIsSpsd = true;
    const double negTol = -1e-12 * std::max(1.0, maxDiag);
    for (Eigen::Index i = 0; i < nLinks; ++i) {
      const size_t si = static_cast<size_t>(i);
      const double d = diag[si];
      if (!std::isfinite(d) || d < negTol) {
        matrixIsSpsd = false;
        break;
      }
      if (d <= 1e-15) {
        isIsolated[si] = true;
        invDiag[si] = 0.0;
        X.row(i).setZero();
      } else {
        isIsolated[si] = false;
        invDiag[si] = 1.0 / d;
      }
    }

    const double targetTol = std::max(residualReduction, 1e-15);
    const int cgMaxIters = (cgFallbackMaxIterations > 0)
                             ? std::min(maxIterations, cgFallbackMaxIterations)
                             : maxIterations;

    std::array<double, 3> bNorm = { 0.0, 0.0, 0.0 };
    std::array<bool, 3> converged = { true, true, true };
    for (int c = 0; c < numCols; ++c) {
      if (!X.col(c).allFinite() || X.col(c).isZero()) {
        X.col(c).setZero();
      }
      bNorm[static_cast<size_t>(c)] = B.col(c).norm();
      if (bNorm[static_cast<size_t>(c)] <= 1e-15) {
        X.col(c).setZero();
        converged[static_cast<size_t>(c)] = true;
      } else {
        converged[static_cast<size_t>(c)] = false;
      }
    }

    auto allColsConverged = [&converged, numCols]() -> bool {
      for (int c = 0; c < numCols; ++c) {
        if (!converged[static_cast<size_t>(c)]) {
          return false;
        }
      }
      return true;
    };

    bool fallbackNeeded = !matrixIsSpsd;
    bool anyNoConvergence = false;

    if (!fallbackNeeded && !allColsConverged()) {
      DenseRowMatrix R(nLinks, numCols);
      fusedSpmmRowMajor(posA, X, R, &B);

      std::array<double, 3> rNorm = { 0.0, 0.0, 0.0 };
      std::array<double, 3> rzOld = { 0.0, 0.0, 0.0 };
      DenseRowMatrix Z(nLinks, numCols);
      DenseRowMatrix P(nLinks, numCols);
      DenseRowMatrix AP(nLinks, numCols);

      for (int c = 0; c < numCols; ++c) {
        const size_t sc = static_cast<size_t>(c);
        if (converged[sc]) {
          R.col(c).setZero();
          Z.col(c).setZero();
          P.col(c).setZero();
          continue;
        }
        rNorm[sc] = R.col(c).norm();
        if (rNorm[sc] <= targetTol * bNorm[sc]) {
          converged[sc] = true;
          R.col(c).setZero();
          Z.col(c).setZero();
          P.col(c).setZero();
        }
      }

      if (!allColsConverged()) {
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nLinks > 512)
#endif
        for (Eigen::Index i = 0; i < nLinks; ++i) {
          const double invD = invDiag[static_cast<size_t>(i)];
          for (int c = 0; c < numCols; ++c) {
            const double zVal = invD * R(i, c);
            Z(i, c) = zVal;
            P(i, c) = zVal;
          }
        }

        for (int c = 0; c < numCols; ++c) {
          const size_t sc = static_cast<size_t>(c);
          if (converged[sc]) {
            P.col(c).setZero();
            continue;
          }
          rzOld[sc] = R.col(c).dot(Z.col(c));
          if (!std::isfinite(rzOld[sc]) || rzOld[sc] <= 0.0) {
            if (rNorm[sc] <= std::max(targetTol, 1e-12) * bNorm[sc]) {
              converged[sc] = true;
              P.col(c).setZero();
            } else if (cgFallbackMaxIterations > 0) {
              fallbackNeeded = true;
            } else {
              anyNoConvergence = true;
              P.col(c).setZero();
            }
          }
        }

        int cgIters = 0;
        while (!fallbackNeeded && !allColsConverged() && cgIters < cgMaxIters) {
          fusedSpmmRowMajor(posA, P, AP);
          cgIters += 1;

          double pAp0 = 0.0;
          double pAp1 = 0.0;
          double pAp2 = 0.0;
          if (numCols == 3) {
#ifdef OPENMP_FOUND
#pragma omp parallel for reduction(+ : pAp0, pAp1, pAp2)                       \
  schedule(static) if (nLinks > 512)
#endif
            for (Eigen::Index i = 0; i < nLinks; ++i) {
              pAp0 += P(i, 0) * AP(i, 0);
              pAp1 += P(i, 1) * AP(i, 1);
              pAp2 += P(i, 2) * AP(i, 2);
            }
          } else {
#ifdef OPENMP_FOUND
#pragma omp parallel for reduction(+ : pAp0, pAp1)                             \
  schedule(static) if (nLinks > 512)
#endif
            for (Eigen::Index i = 0; i < nLinks; ++i) {
              pAp0 += P(i, 0) * AP(i, 0);
              pAp1 += P(i, 1) * AP(i, 1);
            }
          }

          const std::array<double, 3> pAp = { pAp0, pAp1, pAp2 };
          std::array<double, 3> alpha = { 0.0, 0.0, 0.0 };
          for (int c = 0; c < numCols; ++c) {
            const size_t sc = static_cast<size_t>(c);
            if (converged[sc]) {
              continue;
            }
            if (!std::isfinite(pAp[sc]) || pAp[sc] <= 1e-30) {
              if (rNorm[sc] <= std::max(targetTol, 1e-12) * bNorm[sc]) {
                converged[sc] = true;
                P.col(c).setZero();
                R.col(c).setZero();
              } else if (cgFallbackMaxIterations > 0) {
                fallbackNeeded = true;
                break;
              } else {
                anyNoConvergence = true;
                P.col(c).setZero();
                R.col(c).setZero();
              }
            } else {
              alpha[sc] = rzOld[sc] / pAp[sc];
            }
          }
          if (fallbackNeeded) {
            break;
          }

          double rSq0 = 0.0;
          double rSq1 = 0.0;
          double rSq2 = 0.0;
          double rzNew0 = 0.0;
          double rzNew1 = 0.0;
          double rzNew2 = 0.0;

          if (numCols == 3) {
            const double a0 = converged[0] ? 0.0 : alpha[0];
            const double a1 = converged[1] ? 0.0 : alpha[1];
            const double a2 = converged[2] ? 0.0 : alpha[2];
#ifdef OPENMP_FOUND
#pragma omp parallel for reduction(                                            \
    + : rSq0, rSq1, rSq2, rzNew0, rzNew1, rzNew2)                              \
  schedule(static) if (nLinks > 512)
#endif
            for (Eigen::Index i = 0; i < nLinks; ++i) {
              const double invD = invDiag[static_cast<size_t>(i)];
              X(i, 0) += a0 * P(i, 0);
              X(i, 1) += a1 * P(i, 1);
              X(i, 2) += a2 * P(i, 2);
              const double r0 = R(i, 0) - a0 * AP(i, 0);
              const double r1 = R(i, 1) - a1 * AP(i, 1);
              const double r2 = R(i, 2) - a2 * AP(i, 2);
              R(i, 0) = r0;
              R(i, 1) = r1;
              R(i, 2) = r2;
              const double z0 = invD * r0;
              const double z1 = invD * r1;
              const double z2 = invD * r2;
              Z(i, 0) = z0;
              Z(i, 1) = z1;
              Z(i, 2) = z2;
              rSq0 += r0 * r0;
              rSq1 += r1 * r1;
              rSq2 += r2 * r2;
              rzNew0 += r0 * z0;
              rzNew1 += r1 * z1;
              rzNew2 += r2 * z2;
            }
          } else {
            const double a0 = converged[0] ? 0.0 : alpha[0];
            const double a1 = converged[1] ? 0.0 : alpha[1];
#ifdef OPENMP_FOUND
#pragma omp parallel for reduction(+ : rSq0, rSq1, rzNew0, rzNew1)             \
  schedule(static) if (nLinks > 512)
#endif
            for (Eigen::Index i = 0; i < nLinks; ++i) {
              const double invD = invDiag[static_cast<size_t>(i)];
              X(i, 0) += a0 * P(i, 0);
              X(i, 1) += a1 * P(i, 1);
              const double r0 = R(i, 0) - a0 * AP(i, 0);
              const double r1 = R(i, 1) - a1 * AP(i, 1);
              R(i, 0) = r0;
              R(i, 1) = r1;
              const double z0 = invD * r0;
              const double z1 = invD * r1;
              Z(i, 0) = z0;
              Z(i, 1) = z1;
              rSq0 += r0 * r0;
              rSq1 += r1 * r1;
              rzNew0 += r0 * z0;
              rzNew1 += r1 * z1;
            }
          }

          if ((cgIters % 50) == 0) {
            fusedSpmmRowMajor(posA, X, R, &B);
            rSq0 = 0.0;
            rSq1 = 0.0;
            rSq2 = 0.0;
            rzNew0 = 0.0;
            rzNew1 = 0.0;
            rzNew2 = 0.0;
            for (int c = 0; c < numCols; ++c) {
              if (converged[static_cast<size_t>(c)]) {
                R.col(c).setZero();
              }
            }
            for (Eigen::Index i = 0; i < nLinks; ++i) {
              const double invD = invDiag[static_cast<size_t>(i)];
              for (int c = 0; c < numCols; ++c) {
                const double rc = R(i, c);
                const double zc = invD * rc;
                Z(i, c) = zc;
                if (c == 0) {
                  rSq0 += rc * rc;
                  rzNew0 += rc * zc;
                } else if (c == 1) {
                  rSq1 += rc * rc;
                  rzNew1 += rc * zc;
                } else {
                  rSq2 += rc * rc;
                  rzNew2 += rc * zc;
                }
              }
            }
          }

          const std::array<double, 3> rSq = { rSq0, rSq1, rSq2 };
          const std::array<double, 3> rzNew = { rzNew0, rzNew1, rzNew2 };

          for (int c = 0; c < numCols; ++c) {
            const size_t sc = static_cast<size_t>(c);
            if (converged[sc]) {
              continue;
            }
            rNorm[sc] = std::sqrt(std::max(0.0, rSq[sc]));
            if (rNorm[sc] <= targetTol * bNorm[sc]) {
              converged[sc] = true;
              P.col(c).setZero();
              R.col(c).setZero();
            }
          }

          if (allColsConverged()) {
            break;
          }

          if (cgIters >= cgMaxIters) {
            if (cgFallbackMaxIterations > 0) {
              fallbackNeeded = true;
            } else {
              anyNoConvergence = true;
            }
            break;
          }

          std::array<double, 3> beta = { 0.0, 0.0, 0.0 };
          for (int c = 0; c < numCols; ++c) {
            const size_t sc = static_cast<size_t>(c);
            if (converged[sc]) {
              continue;
            }
            if (!std::isfinite(rzNew[sc]) || rzNew[sc] <= 0.0 ||
                rzOld[sc] <= 0.0) {
              beta[sc] = 0.0;
              rzOld[sc] = std::max(0.0, rzNew[sc]);
            } else {
              beta[sc] = rzNew[sc] / rzOld[sc];
              rzOld[sc] = rzNew[sc];
            }
          }

          if (numCols == 3) {
            const double b0 = converged[0] ? 0.0 : beta[0];
            const double b1 = converged[1] ? 0.0 : beta[1];
            const double b2 = converged[2] ? 0.0 : beta[2];
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nLinks > 512)
#endif
            for (Eigen::Index i = 0; i < nLinks; ++i) {
              P(i, 0) = converged[0] ? 0.0 : (Z(i, 0) + b0 * P(i, 0));
              P(i, 1) = converged[1] ? 0.0 : (Z(i, 1) + b1 * P(i, 1));
              P(i, 2) = converged[2] ? 0.0 : (Z(i, 2) + b2 * P(i, 2));
            }
          } else {
            const double b0 = converged[0] ? 0.0 : beta[0];
            const double b1 = converged[1] ? 0.0 : beta[1];
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nLinks > 512)
#endif
            for (Eigen::Index i = 0; i < nLinks; ++i) {
              P(i, 0) = converged[0] ? 0.0 : (Z(i, 0) + b0 * P(i, 0));
              P(i, 1) = converged[1] ? 0.0 : (Z(i, 1) + b1 * P(i, 1));
            }
          }
        }
        iterationsDone += static_cast<size_t>(cgIters);
      }
    }

    Eigen::MatrixX3d sol = Eigen::MatrixX3d::Zero(nLinks, 3);
    sol.leftCols(numCols) = X;

    if (fallbackNeeded) {
      solveBicgstabFallback(sysMatrix,
                            rawRhs,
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
    if (constants.isZero(1e-9)) {
      exitReason = ExitReason::X_TOLERANCE;
      return Eigen::VectorXd::Zero(constants.size());
    }

    const int numCols = is2D ? 2 : 3;
    const Eigen::MatrixX3d rawRhs = unpackVectorToMatrixX3(constants, nLinks);
    const Eigen::MatrixX3d rawInit =
      unpackVectorToMatrixX3(initialSolution, nLinks);

    // assembleLinearSystem produces -L * X = constants; negate both to get
    // SPSD +L * X = -constants.
    const Eigen::SparseMatrix<double> posA = -sysMatrix;
    const Eigen::MatrixXd posB = -rawRhs.leftCols(numCols);
    Eigen::MatrixXd solCols = rawInit.leftCols(numCols);

    pylimer_tools::utils::AMGSolver amgSolver;
    amgSolver.compute(posA);

    int amgIters = 0;
    const double tol = std::max(residualReduction, 1e-15);
    const bool converged =
      amgSolver.solve(posB,
                      solCols,
                      tol,
                      maxIterations,
                      amgIters,
                      /*projectPerComponentZeroModes=*/true);

    iterationsDone += static_cast<size_t>(amgIters);
    exitReason = converged ? ExitReason::X_TOLERANCE : ExitReason::MAX_STEPS;

    Eigen::MatrixX3d sol = Eigen::MatrixX3d::Zero(nLinks, 3);
    sol.leftCols(numCols) = solCols;
    return packMatrixX3ToCoordinates(sol, origCoords, nLinks, is2D);
  }

#ifdef USE_METAL
  [[nodiscard]] SpringRelaxationData buildMetalSpringRelaxationData(
    const MEHPNetwork& net,
    const MEHPLinearSolverConfig& cfg,
    const bool is2D)
  {
    SpringRelaxationData springData;
    springData.springIndexA = net.springIndexA.data();
    springData.springIndexB = net.springIndexB.data();
    springData.springBoxOffset = net.springBoxOffset.data();
    springData.springContourLength = net.springContourLength.data();
    springData.numSprings = net.nrOfSprings;
    springData.breakingThreshold = cfg.springBreakingLength;
    springData.inactiveCutoff =
      (cfg.simplificationMode == StructureSimplificationMode::INACTIVE_ONLY ||
       cfg.simplificationMode == StructureSimplificationMode::INACTIVE_THEN_X2F)
        ? cfg.inactiveRemovalCutoff
        : 0.0;
    springData.is2D = is2D;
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
    resolveEffectiveSLESolver(this->config.solver);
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

#ifdef USE_METAL
  const double initialResidual =
    computeResidualNorm(net, u, forceEvaluator, is2D, gradScratch);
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

#ifdef USE_METAL
  const bool isMetalSolver = (effectiveSolverChoice == SLESolver::METAL_CG);
#endif

  size_t nRemovedInIteration = 0;
  do {
    nRemovedInIteration = 0;

    if (matrixNeedsRebuild) {
      assembleLinearSystem(
        net, kappa, is2D, triplets, diagonal, sysMatrix, constants);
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

#ifndef NDEBUG
    const bool isSelfAdjoint = Eigen::isSelfAdjoint(sysMatrix);
    assert(isSelfAdjoint);
#endif

    const Eigen::Index nLinks = static_cast<Eigen::Index>(net.nrOfLinks);
    Eigen::VectorXd finalCoordinates;
    bool interruptRequested = false;

#ifdef USE_METAL
    bool hasMetalSpringEval = false;
    uint32_t metalTotalFlagged = 0;
#endif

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
        finalCoordinates = solveIterativeScalar(solver,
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
        Eigen::ConjugateGradient<
          Eigen::SparseMatrix<double>,
          Eigen::Lower | Eigen::Upper,
          Eigen::IncompleteCholesky<double, Eigen::Lower | Eigen::Upper>>
          solver;
        finalCoordinates = solveIterativeScalar(solver,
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
        finalCoordinates = solveIterativeScalar(solver,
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
        finalCoordinates = solveIterativeScalar(solver,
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
        finalCoordinates = solveIterativeScalar(solver,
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
        finalCoordinates = solveIterativeScalar(solver,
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
        finalCoordinates = solveIterativeScalar(solver,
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
            return Eigen::gradientDescent(
              sysMatrix,
              bCol,
              this->config.gradientDescentLearningRate,
              this->config.residualReduction,
              this->config.maxIterations,
              colIterations,
              initCol,
              -1.0,
              [&callbacks, &interruptRequested](int, const Eigen::VectorXd&) {
                if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
                  interruptRequested = true;
                  return true;
                }
                return false;
              });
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
            return Eigen::gradientDescentBarzilaiBorwein(
              sysMatrix,
              bCol,
              this->config.gradientDescentLearningRate,
              this->config.residualReduction,
              this->config.maxIterations,
              colIterations,
              shortAlpha,
              initCol,
              -1.0,
              [&callbacks, &interruptRequested](int, const Eigen::VectorXd&) {
                if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
                  interruptRequested = true;
                  return true;
                }
                return false;
              });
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
            return Eigen::gradientDescentHeavyBallBarzilaiBorwein(
              sysMatrix,
              bCol,
              this->config.gradientDescentLearningRate,
              this->config.residualReduction,
              this->config.maxIterations,
              colIterations,
              initCol,
              -1.0,
              [&callbacks, &interruptRequested](int, const Eigen::VectorXd&) {
                if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
                  interruptRequested = true;
                  return true;
                }
                return false;
              });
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
        finalCoordinates = solveDirectScalar(solver,
                                             sysMatrix,
                                             constants,
                                             net.coordinates,
                                             nLinks,
                                             is2D,
                                             effectiveSolverChoice,
                                             result.exitReason);
        break;
      }
      case SLESolver::SIMPLICIAL_LDLT: {
        Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;
        finalCoordinates = solveDirectScalar(solver,
                                             sysMatrix,
                                             constants,
                                             net.coordinates,
                                             nLinks,
                                             is2D,
                                             effectiveSolverChoice,
                                             result.exitReason);
        break;
      }
      case SLESolver::SPARSE_LU: {
        Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
        finalCoordinates = solveDirectScalar(solver,
                                             sysMatrix,
                                             constants,
                                             net.coordinates,
                                             nLinks,
                                             is2D,
                                             effectiveSolverChoice,
                                             result.exitReason);
        break;
      }
      case SLESolver::SPARSE_QR: {
        Eigen::SparseQR<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>>
          solver;
        finalCoordinates = solveDirectScalar(solver,
                                             sysMatrix,
                                             constants,
                                             net.coordinates,
                                             nLinks,
                                             is2D,
                                             effectiveSolverChoice,
                                             result.exitReason);
        break;
      }
      case SLESolver::ACCELERATE_LLT: {
#ifdef __APPLE__
        Eigen::AccelerateLLT<Eigen::SparseMatrix<double>> solver;
        finalCoordinates = solveDirectScalar(solver,
                                             sysMatrix,
                                             constants,
                                             net.coordinates,
                                             nLinks,
                                             is2D,
                                             effectiveSolverChoice,
                                             result.exitReason);
        break;
#else
        throw std::invalid_argument(
          "AccelerateLLT solver is only available on Apple platforms.");
#endif
      }
      case SLESolver::ACCELERATE_LDLT: {
#ifdef __APPLE__
        Eigen::AccelerateLDLT<Eigen::SparseMatrix<double>> solver;
        finalCoordinates = solveDirectScalar(solver,
                                             sysMatrix,
                                             constants,
                                             net.coordinates,
                                             nLinks,
                                             is2D,
                                             effectiveSolverChoice,
                                             result.exitReason);
        break;
#else
        throw std::invalid_argument(
          "AccelerateLDLT solver is only available on Apple platforms.");
#endif
      }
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
      case SLESolver::BLOCK_CONJUGATE_GRADIENT: {
        finalCoordinates = solveBlockConjugateGradientWithFallback(
          sysMatrix,
          constants,
          initialSolution,
          net.coordinates,
          nLinks,
          is2D,
          this->config.residualReduction,
          this->config.maxIterations,
          this->config.cgFallbackMaxIterations,
          effectiveSolverChoice,
          result.cgFallbackTriggered,
          iterationsDone,
          result.exitReason);
        break;
      }
      case SLESolver::METAL_CG: {
#ifdef USE_METAL
        if (constants.isZero(1e-9)) {
          finalCoordinates = Eigen::VectorXd::Zero(constants.size());
          result.exitReason = ExitReason::X_TOLERANCE;
          break;
        }
        const SpringRelaxationData springData =
          buildMetalSpringRelaxationData(net, this->config, is2D);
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
        result.exitReason =
          (stepResult.solverIterations >= this->config.maxIterations)
            ? ExitReason::MAX_STEPS
            : ExitReason::X_TOLERANCE;
        hasMetalSpringEval = true;
        metalTotalFlagged = stepResult.totalFlagged;
        finalCoordinates = stepResult.solutionCoordinates;
        break;
#else
        throw std::runtime_error(
          "Metal acceleration is not enabled in this build.");
#endif
      }
      default:
        throw std::invalid_argument("Unsupported SLESolver enumerator.");
    }

    u = finalCoordinates - net.coordinates;
    zeroZDisplacementsIf2D(u, net.nrOfLinks, is2D);

    iterationsDone += 1;

    if (interruptRequested) {
      wasInterrupted = true;
      if (callbacks.onStep) {
        callbacks.onStep(iterationsDone);
      }
      break;
    }

#ifdef USE_METAL
    const double currentResidual =
      computeResidualNorm(net, u, forceEvaluator, is2D, gradScratch);
    if (isMetalSolver) {
      if (!hasMetalSpringEval && !constants.isZero(1e-9)) {
        const SpringRelaxationData springData =
          buildMetalSpringRelaxationData(net, this->config, is2D);
        const SpringEvaluationResult evalResult =
          evaluateSpringStrainAndInactivityMetal(net.nrOfLinks, springData);
        hasMetalSpringEval = true;
        metalTotalFlagged = evalResult.totalFlagged;
      }

      if (hasMetalSpringEval && metalTotalFlagged == 0 &&
          this->config.simplificationMode ==
            StructureSimplificationMode::NO_SIMPLIFICATION &&
          currentResidual <= initialResidual * this->config.residualReduction) {
        if (callbacks.onStep) {
          callbacks.onStep(iterationsDone);
        }
        if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
          wasInterrupted = true;
        }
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
          const std::vector<BrokenSpringInfo> brokenUpdates =
            net.removeSpringsAndCollectMatrixUpdates(
              brokenSpringIndices, kappa, &constants, is2D);
          if (!brokenUpdates.empty()) {
            cumulativeBrokenSinceRebuild += brokenUpdates.size();
            const bool shouldRebuildDueToThreshold =
              (this->config.inPlaceRebuildThreshold >= 0.0 &&
               totalSpringsAtLastRebuild > 0 &&
               (static_cast<double>(cumulativeBrokenSinceRebuild) /
                static_cast<double>(totalSpringsAtLastRebuild)) >=
                 this->config.inPlaceRebuildThreshold);
            if (shouldRebuildDueToThreshold) {
              matrixNeedsRebuild = true;
            } else {
              applyInPlaceMatrixUpdates(sysMatrix, brokenUpdates);
              matrixNeedsRebuild = false;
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

    if (callbacks.onStep) {
      callbacks.onStep(iterationsDone);
    }

    if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
      wasInterrupted = true;
      break;
    }
  } while (net.nrOfStrands > 0 && nRemovedInIteration > 0);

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
