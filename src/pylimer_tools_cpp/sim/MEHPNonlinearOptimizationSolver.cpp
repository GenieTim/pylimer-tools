#include "MEHPNonlinearOptimizationSolver.h"
#include "../utils/utilityMacros.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::sim::mehp {

namespace {

  [[nodiscard]] bool requiresFiniteBounds(const NonlinearSolverAlgorithm alg)
  {
    switch (alg) {
      case NonlinearSolverAlgorithm::LD_MMA:
      case NonlinearSolverAlgorithm::GN_DIRECT:
      case NonlinearSolverAlgorithm::GN_CRS2_LM:
      case NonlinearSolverAlgorithm::GD_STOGO:
        return true;
      default:
        return false;
    }
  }

  [[nodiscard]] ExitReason mapNloptResultToExitReason(
    const nlopt::result nloptRes,
    const bool interrupted)
  {
    if (interrupted) {
      return ExitReason::INTERRUPT;
    }
    switch (nloptRes) {
      case nlopt::FTOL_REACHED:
      case nlopt::STOPVAL_REACHED:
        return ExitReason::F_TOLERANCE;
      case nlopt::XTOL_REACHED:
      case nlopt::SUCCESS:
        return ExitReason::X_TOLERANCE;
      case nlopt::MAXEVAL_REACHED:
      case nlopt::MAXTIME_REACHED:
        return ExitReason::MAX_STEPS;
      case nlopt::ROUNDOFF_LIMITED:
        return ExitReason::NO_STEPS_POSSIBLE;
      case nlopt::FORCED_STOP:
        return ExitReason::OTHER;
      case nlopt::FAILURE:
      case nlopt::INVALID_ARGS:
      case nlopt::OUT_OF_MEMORY:
        return ExitReason::FAILURE;
      default:
        return ExitReason::OTHER;
    }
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

  struct ObjectiveContext
  {
    const MEHPNetwork& net;
    const MEHPForceEvaluator& forceEvaluator;
    const MEHPSolveCallbacks& callbacks;
    nlopt::opt& opt;
    Eigen::VectorXd& uLive;
    bool is2D;
    size_t totalEvalBase;
    bool interrupted;
    std::exception_ptr callbackException;
    size_t evalCount;
    Eigen::VectorXd springVectorsScratch;

    ObjectiveContext(const MEHPNetwork& netRef,
                     const MEHPForceEvaluator& evaluatorRef,
                     const MEHPSolveCallbacks& callbacksRef,
                     nlopt::opt& optRef,
                     Eigen::VectorXd& uRef,
                     const bool is2DMode,
                     const size_t evalBase)
      : net(netRef)
      , forceEvaluator(evaluatorRef)
      , callbacks(callbacksRef)
      , opt(optRef)
      , uLive(uRef)
      , is2D(is2DMode)
      , totalEvalBase(evalBase)
      , interrupted(false)
      , callbackException(nullptr)
      , evalCount(0)
    {
    }

    ObjectiveContext(const ObjectiveContext&) = delete;
    ObjectiveContext& operator=(const ObjectiveContext&) = delete;
  };

  double nloptObjectiveCallback(const unsigned n,
                                const double* const x,
                                double* const grad,
                                void* const fData)
  {
    ObjectiveContext* const ctx = static_cast<ObjectiveContext*>(fData);
    if (ctx->interrupted) {
      return HUGE_VAL;
    }

    try {
      if (ctx->callbacks.shouldInterrupt && ctx->callbacks.shouldInterrupt()) {
        ctx->interrupted = true;
        ctx->opt.force_stop();
        return HUGE_VAL;
      }

      ctx->uLive =
        Eigen::Map<const Eigen::VectorXd>(x, static_cast<Eigen::Index>(n));
      zeroZDisplacementsIf2D(ctx->uLive, ctx->net.nrOfLinks, ctx->is2D);

      ctx->net.evaluateSpringVectorsInto(
        ctx->uLive, ctx->is2D, ctx->springVectorsScratch);
      const double energy =
        ctx->forceEvaluator.evaluateNetworkEnergyAndGradientUnchecked(
          ctx->net, ctx->springVectorsScratch, ctx->is2D, grad);

      RUNTIME_EXP_IFN(
        std::isfinite(energy),
        "Non-finite energy encountered during nonlinear optimization.");
      if (grad != nullptr) {
        Eigen::Map<Eigen::VectorXd> gradMap(grad, static_cast<Eigen::Index>(n));
        if (ctx->is2D && ctx->net.nrOfLinks > 0) {
          gradMap.reshaped(3, static_cast<Eigen::Index>(ctx->net.nrOfLinks))
            .row(2)
            .setZero();
        }
        RUNTIME_EXP_IFN(
          gradMap.allFinite(),
          "Non-finite gradient encountered during nonlinear optimization.");
      }

      ctx->evalCount += 1;
      if (ctx->callbacks.onStep) {
        ctx->callbacks.onStep(ctx->totalEvalBase + ctx->evalCount);
      }
      return energy;
    } catch (...) {
      ctx->callbackException = std::current_exception();
      ctx->opt.force_stop();
      return HUGE_VAL;
    }
  }

  /**
   * @brief Norm of the net forces on the links (`residual`), and the largest
   * one which still counts as mechanical equilibrium (`limit`): a fraction of
   * the spring forces acting on the links.
   */
  struct ForceBalance
  {
    double residual;
    double limit;
  };

  [[nodiscard]] ForceBalance evaluateForceBalance(
    const MEHPNetwork& net,
    const Eigen::VectorXd& u,
    const MEHPForceEvaluator& forceEvaluator,
    const double maxRelativeResidual,
    const bool is2D)
  {
    const Eigen::VectorXd springVectors = net.evaluateSpringVectors(u, is2D);
    Eigen::VectorXd gradient(u.size());
    (void)forceEvaluator.evaluateNetworkEnergyAndGradient(
      net, springVectors, is2D, gradient.data());
    zeroZDisplacementsIf2D(gradient, net.nrOfLinks, is2D);

    Eigen::VectorXd tension =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(net.nrOfLinks));
    for (Eigen::Index s = 0; s < static_cast<Eigen::Index>(net.nrOfSprings);
         ++s) {
      // a looping spring exerts no net force
      if (net.springIndexA[s] == net.springIndexB[s]) {
        continue;
      }
      const double magnitude =
        forceEvaluator
          .evaluateSpringForce(springVectors.segment<3>(3 * s),
                               net.springContourLength[s])
          .norm();
      tension[net.springIndexA[s]] += magnitude;
      tension[net.springIndexB[s]] += magnitude;
    }
    // the absolute term covers networks which collapse entirely
    return { gradient.norm(),
             std::max(maxRelativeResidual * tension.norm(),
                      1e-6 * forceEvaluator.getKappa() *
                        std::sqrt(static_cast<double>(net.nrOfLinks))) };
  }

  [[nodiscard]] std::vector<Eigen::Matrix3d> buildRegularizedInverseBlocks(
    const std::vector<Eigen::Matrix3d>& blockDiag,
    const bool is2D)
  {
    const size_t nLinks = blockDiag.size();
    std::vector<Eigen::Matrix3d> invBlocks(nLinks, Eigen::Matrix3d::Zero());

#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nLinks > 512)
#endif
    for (size_t i = 0; i < nLinks; ++i) {
      if (is2D) {
        const Eigen::Matrix2d b2 =
          0.5 * (blockDiag[i].topLeftCorner<2, 2>() +
                 blockDiag[i].topLeftCorner<2, 2>().transpose());
        const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(b2);
        if (eig.info() != Eigen::Success) {
          continue;
        }
        const double maxEig = eig.eigenvalues().maxCoeff();
        if (!std::isfinite(maxEig) || maxEig <= 1e-15) {
          continue;
        }
        const double lmFloor = std::max(1e-12, 1e-6 * maxEig);
        const Eigen::Vector2d invDiagEigs(
          1.0 / std::max(eig.eigenvalues()[0], lmFloor),
          1.0 / std::max(eig.eigenvalues()[1], lmFloor));
        invBlocks[i].topLeftCorner<2, 2>().noalias() =
          eig.eigenvectors() * invDiagEigs.asDiagonal() *
          eig.eigenvectors().transpose();
      } else {
        const Eigen::Matrix3d b3 =
          0.5 * (blockDiag[i] + blockDiag[i].transpose());
        const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(b3);
        if (eig.info() != Eigen::Success) {
          continue;
        }
        const double maxEig = eig.eigenvalues().maxCoeff();
        if (!std::isfinite(maxEig) || maxEig <= 1e-15) {
          continue;
        }
        const double lmFloor = std::max(1e-12, 1e-6 * maxEig);
        const Eigen::Vector3d invDiagEigs(
          1.0 / std::max(eig.eigenvalues()[0], lmFloor),
          1.0 / std::max(eig.eigenvalues()[1], lmFloor),
          1.0 / std::max(eig.eigenvalues()[2], lmFloor));
        invBlocks[i].noalias() = eig.eigenvectors() * invDiagEigs.asDiagonal() *
                                 eig.eigenvectors().transpose();
      }
    }
    return invBlocks;
  }

  void applyBlockJacobiPreconditioner(
    const std::vector<Eigen::Matrix3d>& invBlocks,
    const Eigen::VectorXd& r,
    Eigen::VectorXd& z,
    const bool is2D)
  {
    const size_t nLinks = invBlocks.size();
    z.resize(static_cast<Eigen::Index>(3 * nLinks));
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nLinks > 512)
#endif
    for (size_t i = 0; i < nLinks; ++i) {
      const Eigen::Index i3 = 3 * static_cast<Eigen::Index>(i);
      z.segment<3>(i3).noalias() = invBlocks[i] * r.segment<3>(i3);
      if (is2D) {
        z[i3 + 2] = 0.0;
      }
    }
  }

  [[nodiscard]] double computeSafeMaxStepFjc(
    const MEHPNetwork& net,
    const Eigen::VectorXd& springVectors,
    const Eigen::VectorXd& direction,
    const double segmentLength,
    const bool is2D)
  {
    double alphaMax = 1.0;
    const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
    for (Eigen::Index s = 0; s < nSprings; ++s) {
      const int idxA = net.springIndexA[s];
      const int idxB = net.springIndexB[s];
      if (idxA < 0 || idxB < 0 || idxA == idxB) {
        continue;
      }
      const Eigen::Index a3 = 3 * static_cast<Eigen::Index>(idxA);
      const Eigen::Index b3 = 3 * static_cast<Eigen::Index>(idxB);
      const Eigen::Vector3d dr(springVectors[3 * s],
                               springVectors[3 * s + 1],
                               is2D ? 0.0 : springVectors[3 * s + 2]);
      const Eigen::Vector3d ds(direction[b3] - direction[a3],
                               direction[b3 + 1] - direction[a3 + 1],
                               is2D ? 0.0
                                    : (direction[b3 + 2] - direction[a3 + 2]));

      const double rMax = 0.9998 * segmentLength * net.springContourLength[s];
      if (rMax <= 0.0) {
        continue;
      }
      const double dr2 = dr.squaredNorm();
      const double ds2 = ds.squaredNorm();
      if (ds2 <= 0.0) {
        continue;
      }
      const double rMax2 = rMax * rMax;
      if (dr2 < rMax2) {
        if ((dr + alphaMax * ds).squaredNorm() > rMax2) {
          const double b = dr.dot(ds);
          const double c = dr2 - rMax2;
          const double disc = std::max(0.0, (b * b) - (ds2 * c));
          const double tRoot = (-b + std::sqrt(disc)) / ds2;
          if (std::isfinite(tRoot) && tRoot > 0.0) {
            alphaMax = std::min(alphaMax, 0.95 * tRoot);
          }
        }
      }
    }
    return std::max(alphaMax, 1e-12);
  }

  [[nodiscard]] ExitReason solveNewtonCgPass(
    const MEHPNetwork& net,
    Eigen::VectorXd& u,
    const MEHPForceEvaluator& forceEvaluator,
    const MEHPNonlinearSolverConfig& cfg,
    const bool is2D,
    const MEHPSolveCallbacks& callbacks,
    const size_t maxEvalsPerPass,
    size_t& totalEvaluations,
    bool& wasInterrupted)
  {
    const size_t nLinks = net.nrOfLinks;
    const Eigen::Index nDofs = static_cast<Eigen::Index>(3 * nLinks);
    zeroZDisplacementsIf2D(u, nLinks, is2D);

    Eigen::VectorXd springVectors;
    Eigen::VectorXd g(nDofs);
    net.evaluateSpringVectorsInto(u, is2D, springVectors);
    double energy = forceEvaluator.evaluateNetworkEnergyAndGradientUnchecked(
      net, springVectors, is2D, g.data());
    if (is2D && nLinks > 0) {
      g.reshaped(3, static_cast<Eigen::Index>(nLinks)).row(2).setZero();
    }
    RUNTIME_EXP_IFN(
      std::isfinite(energy) && g.allFinite(),
      "Non-finite energy or gradient encountered at Newton-CG start.");

    size_t evalsInPass = 1;
    totalEvaluations += 1;
    if (callbacks.onStep) {
      callbacks.onStep(totalEvaluations);
    }

    const double gradNorm0 = g.norm();
    if (gradNorm0 == 0.0) {
      return ExitReason::X_TOLERANCE;
    }

    double gradNorm = gradNorm0;
    const double relGradTol =
      (cfg.xtol > 0.0) ? std::max(1e-12, cfg.xtol) : 1e-12;
    const double gradScale =
      std::min(std::max(1.0, gradNorm0),
               std::max(1.0, std::sqrt(static_cast<double>(nLinks))));
    const double gradStopTol = relGradTol * gradScale;
    const double relaxedGradForStepStop =
      std::max(1e-8, std::sqrt(std::max(cfg.xtol, cfg.ftol))) * gradScale;

    if (gradNorm <= gradStopTol) {
      return ExitReason::X_TOLERANCE;
    }

    const NonGaussianSpringForceEvaluator* const ngEval =
      dynamic_cast<const NonGaussianSpringForceEvaluator*>(&forceEvaluator);

    Eigen::VectorXd s(nDofs);
    Eigen::VectorXd r(nDofs);
    Eigen::VectorXd z(nDofs);
    Eigen::VectorXd p(nDofs);
    Eigen::VectorXd hp(nDofs);
    Eigen::VectorXd uTrial(nDofs);
    Eigen::VectorXd springVectorsTrial;

    const size_t maxInnerCgBase =
      std::min<size_t>(1000, std::max<size_t>(50, static_cast<size_t>(nDofs)));

    while (evalsInPass < maxEvalsPerPass) {
      if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
        wasInterrupted = true;
        return ExitReason::INTERRUPT;
      }

      const std::vector<Eigen::Matrix3d> blockDiag =
        forceEvaluator.evaluateNetworkBlockDiagonal(net, u, is2D);
      const std::vector<Eigen::Matrix3d> invBlocks =
        buildRegularizedInverseBlocks(blockDiag, is2D);

      // Eisenstat-Walker forcing term for truncated Newton-CG
      const double etaK =
        std::clamp(std::sqrt(gradNorm / std::max(gradNorm0, 1e-30)), 1e-6, 0.5);

      s.setZero();
      r = -g;
      applyBlockJacobiPreconditioner(invBlocks, r, z, is2D);
      p = z;
      double rzOld = r.dot(z);

      if (!std::isfinite(rzOld) || rzOld <= 0.0) {
        s = -g;
      } else {
        const size_t remainingBudget = maxEvalsPerPass - evalsInPass;
        const size_t maxInner = std::min(maxInnerCgBase, remainingBudget);
        for (size_t inner = 0; inner < maxInner; ++inner) {
          if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
            wasInterrupted = true;
            return ExitReason::INTERRUPT;
          }

          hp =
            forceEvaluator.evaluateNetworkHessianVectorProduct(net, u, p, is2D);
          if (is2D && nLinks > 0) {
            hp.reshaped(3, static_cast<Eigen::Index>(nLinks)).row(2).setZero();
          }
          evalsInPass += 1;
          totalEvaluations += 1;
          if (callbacks.onStep) {
            callbacks.onStep(totalEvaluations);
          }

          const double pHp = p.dot(hp);
          const double pNorm2 = p.squaredNorm();
          if (!std::isfinite(pHp) || pHp <= 1e-14 * pNorm2) {
            // Steihaug-Toint negative/zero curvature exit
            if (inner == 0) {
              s = p;
            }
            break;
          }

          const double alphaCg = rzOld / pHp;
          s.noalias() += alphaCg * p;
          r.noalias() -= alphaCg * hp;

          if (r.norm() <= etaK * gradNorm) {
            break;
          }

          applyBlockJacobiPreconditioner(invBlocks, r, z, is2D);
          const double rzNew = r.dot(z);
          if (!std::isfinite(rzNew) || rzNew <= 0.0) {
            break;
          }
          const double betaCg = rzNew / rzOld;
          p = z + betaCg * p;
          rzOld = rzNew;
        }
      }

      if (is2D && nLinks > 0) {
        s.reshaped(3, static_cast<Eigen::Index>(nLinks)).row(2).setZero();
      }

      double gs = g.dot(s);
      bool usedSteepestFallback = false;
      if (!std::isfinite(gs) || gs >= 0.0) {
        s = -g;
        gs = g.dot(s);
        usedSteepestFallback = true;
      }

      if (!std::isfinite(gs) || gs >= 0.0) {
        return ExitReason::NO_STEPS_POSSIBLE;
      }

      auto runBacktracking = [&](const Eigen::VectorXd& dir,
                                 const double dirSlope,
                                 double& outNewEnergy,
                                 Eigen::VectorXd& outNewSpringVecs) -> bool {
        double alpha = 1.0;
        if (ngEval != nullptr) {
          alpha = computeSafeMaxStepFjc(
            net, springVectors, dir, ngEval->getSegmentLength(), is2D);
        }
        constexpr double c1 = 1e-4;
        for (int ls = 0; ls < 40 && evalsInPass < maxEvalsPerPass; ++ls) {
          if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
            wasInterrupted = true;
            return false;
          }
          uTrial = u + alpha * dir;
          zeroZDisplacementsIf2D(uTrial, nLinks, is2D);
          net.evaluateSpringVectorsInto(uTrial, is2D, outNewSpringVecs);
          const double eTrial =
            forceEvaluator.evaluateNetworkEnergyAndGradientUnchecked(
              net, outNewSpringVecs, is2D, nullptr);
          evalsInPass += 1;
          totalEvaluations += 1;
          if (callbacks.onStep) {
            callbacks.onStep(totalEvaluations);
          }

          if (std::isfinite(eTrial) &&
              eTrial <= energy + c1 * alpha * dirSlope) {
            outNewEnergy = eTrial;
            return true;
          }
          alpha *= 0.5;
        }
        return false;
      };

      double newEnergy = energy;
      bool accepted = runBacktracking(s, gs, newEnergy, springVectorsTrial);
      if (wasInterrupted) {
        return ExitReason::INTERRUPT;
      }
      if (!accepted && !usedSteepestFallback && evalsInPass < maxEvalsPerPass) {
        s = -g;
        gs = g.dot(s);
        if (std::isfinite(gs) && gs < 0.0) {
          accepted = runBacktracking(s, gs, newEnergy, springVectorsTrial);
          if (wasInterrupted) {
            return ExitReason::INTERRUPT;
          }
        }
      }

      if (!accepted) {
        if (evalsInPass >= maxEvalsPerPass) {
          return ExitReason::MAX_STEPS;
        }
        return ExitReason::NO_STEPS_POSSIBLE;
      }

      const double stepNorm = (uTrial - u).norm();
      const double deltaEnergy = std::abs(energy - newEnergy);
      u = uTrial;
      springVectors.swap(springVectorsTrial);
      energy = forceEvaluator.evaluateNetworkEnergyAndGradientUnchecked(
        net, springVectors, is2D, g.data());
      if (is2D && nLinks > 0) {
        g.reshaped(3, static_cast<Eigen::Index>(nLinks)).row(2).setZero();
      }
      RUNTIME_EXP_IFN(
        std::isfinite(energy) && g.allFinite(),
        "Non-finite energy or gradient encountered during Newton-CG.");
      evalsInPass += 1;
      totalEvaluations += 1;
      if (callbacks.onStep) {
        callbacks.onStep(totalEvaluations);
      }

      gradNorm = g.norm();

      if (gradNorm <= gradStopTol) {
        return ExitReason::X_TOLERANCE;
      }
      if (cfg.xtol > 0.0 && stepNorm <= cfg.xtol * std::max(1.0, u.norm()) &&
          gradNorm <= relaxedGradForStepStop) {
        return ExitReason::X_TOLERANCE;
      }
      if (cfg.ftol > 0.0 &&
          deltaEnergy <= cfg.ftol * std::max(1.0, std::abs(energy)) &&
          gradNorm <= relaxedGradForStepStop) {
        return ExitReason::F_TOLERANCE;
      }
    }

    return ExitReason::MAX_STEPS;
  }

} // namespace

nlopt::algorithm
nloptAlgorithmToNlopt(const NonlinearSolverAlgorithm alg)
{
  switch (alg) {
    case NonlinearSolverAlgorithm::LD_MMA:
      return nlopt::LD_MMA;
    case NonlinearSolverAlgorithm::LD_LBFGS:
      return nlopt::LD_LBFGS;
    case NonlinearSolverAlgorithm::LD_SLSQP:
      return nlopt::LD_SLSQP;
    case NonlinearSolverAlgorithm::LD_TNEWTON:
      return nlopt::LD_TNEWTON;
    case NonlinearSolverAlgorithm::LD_TNEWTON_RESTART:
      return nlopt::LD_TNEWTON_RESTART;
    case NonlinearSolverAlgorithm::LD_TNEWTON_PRECOND:
      return nlopt::LD_TNEWTON_PRECOND;
    case NonlinearSolverAlgorithm::LD_TNEWTON_PRECOND_RESTART:
      return nlopt::LD_TNEWTON_PRECOND_RESTART;
    case NonlinearSolverAlgorithm::LD_VAR1:
      return nlopt::LD_VAR1;
    case NonlinearSolverAlgorithm::LD_VAR2:
      return nlopt::LD_VAR2;
    case NonlinearSolverAlgorithm::LN_SBPLX:
      return nlopt::LN_SBPLX;
    case NonlinearSolverAlgorithm::LN_BOBYQA:
      return nlopt::LN_BOBYQA;
    case NonlinearSolverAlgorithm::LN_NELDERMEAD:
      return nlopt::LN_NELDERMEAD;
    case NonlinearSolverAlgorithm::LN_COBYLA:
      return nlopt::LN_COBYLA;
    case NonlinearSolverAlgorithm::LN_NEWUOA:
      return nlopt::LN_NEWUOA;
    case NonlinearSolverAlgorithm::LN_NEWUOA_BOUND:
      return nlopt::LN_NEWUOA_BOUND;
    case NonlinearSolverAlgorithm::LN_PRAXIS:
      return nlopt::LN_PRAXIS;
    case NonlinearSolverAlgorithm::GN_DIRECT:
      return nlopt::GN_DIRECT;
    case NonlinearSolverAlgorithm::GN_CRS2_LM:
      return nlopt::GN_CRS2_LM;
    case NonlinearSolverAlgorithm::GD_STOGO:
      return nlopt::GD_STOGO;
    default:
      throw std::invalid_argument(
        "Unsupported NonlinearSolverAlgorithm enumerator with integer value " +
        std::to_string(static_cast<int>(alg)) + ".");
  }
}

NonlinearOptimizationSolver::NonlinearOptimizationSolver(
  const MEHPNonlinearSolverConfig& solverConfig)
  : config(solverConfig)
{
}

const MEHPNonlinearSolverConfig&
NonlinearOptimizationSolver::getConfig() const
{
  return this->config;
}

void
NonlinearOptimizationSolver::setConfig(
  const MEHPNonlinearSolverConfig& newConfig)
{
  this->config = newConfig;
}

MEHPSolveResult
NonlinearOptimizationSolver::solve(MEHPNetwork& net,
                                   Eigen::VectorXd& u,
                                   const MEHPForceEvaluator& forceEvaluator,
                                   const bool is2D,
                                   const MEHPSolveCallbacks& callbacks) const
{
  INVALIDARG_EXP_IFN(
    this->config.slipMode == SlipMode::FIXED,
    "NonlinearOptimizationSolver only supports SlipMode::FIXED.");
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
  INVALIDARG_EXP_IFN(this->config.maxNrOfSteps > 0,
                     "maxNrOfSteps must be positive.");
  INVALIDARG_EXP_IFN(std::isfinite(this->config.xtol) &&
                       this->config.xtol >= 0.0,
                     "xtol must be finite and non-negative.");
  INVALIDARG_EXP_IFN(std::isfinite(this->config.ftol) &&
                       this->config.ftol >= 0.0,
                     "ftol must be finite and non-negative.");
  INVALIDARG_EXP_IFN(std::isfinite(this->config.maxRelativeResidual) &&
                       this->config.maxRelativeResidual > 0.0,
                     "maxRelativeResidual must be finite and positive.");

  const bool useNewtonCg =
    this->config.algorithm == NonlinearSolverAlgorithm::NEWTON_CG;
  // throws for unknown algorithms
  std::optional<nlopt::algorithm> nloptAlg;
  if (!useNewtonCg) {
    nloptAlg = nloptAlgorithmToNlopt(this->config.algorithm);
  }

  net.validate(u);

  MEHPSolveResult result;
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

  const bool boundedDomain = requiresFiniteBounds(this->config.algorithm);
  const int maxEvalsPerPass = static_cast<int>(std::min<long int>(
    this->config.maxNrOfSteps, std::numeric_limits<int>::max()));

  size_t totalEvaluations = 0;
  bool wasInterrupted = false;
  // evaluations and residual since the last topology change
  size_t evalsAtRoundStart = 0;
  double previousResidual = std::numeric_limits<double>::infinity();
  const auto remainingEvaluations = [&]() -> size_t {
    const size_t used = totalEvaluations - evalsAtRoundStart;
    const size_t budget = static_cast<size_t>(maxEvalsPerPass);
    return used < budget ? budget - used : 0;
  };

  do {
    if (net.nrOfLinks == 0 || net.nrOfSprings == 0 || net.nrOfStrands == 0) {
      result.exitReason = ExitReason::X_TOLERANCE;
      break;
    }

    if (callbacks.shouldInterrupt && callbacks.shouldInterrupt()) {
      wasInterrupted = true;
      break;
    }

    if (useNewtonCg) {
      result.exitReason =
        solveNewtonCgPass(net,
                          u,
                          forceEvaluator,
                          this->config,
                          is2D,
                          callbacks,
                          static_cast<size_t>(maxEvalsPerPass),
                          totalEvaluations,
                          wasInterrupted);
      if (wasInterrupted) {
        break;
      }
    } else {
      const size_t nDofs = 3 * net.nrOfLinks;
      std::vector<double> uVec(nDofs, 0.0);
      Eigen::Map<Eigen::VectorXd>(uVec.data(),
                                  static_cast<Eigen::Index>(nDofs)) = u;

      std::vector<double> lowerBounds(nDofs, -HUGE_VAL);
      std::vector<double> upperBounds(nDofs, HUGE_VAL);
      for (size_t linkIdx = 0; linkIdx < net.nrOfLinks; ++linkIdx) {
        for (size_t dir = 0; dir < 3; ++dir) {
          const size_t idx = 3 * linkIdx + dir;
          if (is2D && dir == 2) {
            lowerBounds[idx] = 0.0;
            upperBounds[idx] = 0.0;
            uVec[idx] = 0.0;
          } else if (boundedDomain) {
            const double boundHalf =
              std::max(net.L[dir], std::abs(uVec[idx]) + net.L[dir]);
            lowerBounds[idx] = -boundHalf;
            upperBounds[idx] = boundHalf;
          }
        }
      }

      nlopt::opt opt(nloptAlg.value(), static_cast<unsigned int>(nDofs));
      opt.set_exceptions_enabled(false);
      opt.set_lower_bounds(lowerBounds);
      opt.set_upper_bounds(upperBounds);
      opt.set_xtol_rel(this->config.xtol);
      opt.set_ftol_rel(this->config.ftol);
      opt.set_ftol_abs(0.0);
      opt.set_maxeval(static_cast<int>(static_cast<size_t>(maxEvalsPerPass) -
                                       (totalEvaluations - evalsAtRoundStart)));

      ObjectiveContext ctx(
        net, forceEvaluator, callbacks, opt, u, is2D, totalEvaluations);
      opt.set_min_objective(nloptObjectiveCallback, &ctx);

      double minEnergy = 0.0;
      const nlopt::result nloptRes = opt.optimize(uVec, minEnergy);

      u = Eigen::Map<const Eigen::VectorXd>(uVec.data(),
                                            static_cast<Eigen::Index>(nDofs));
      zeroZDisplacementsIf2D(u, net.nrOfLinks, is2D);

      if (ctx.callbackException != nullptr) {
        std::rethrow_exception(ctx.callbackException);
      }

      totalEvaluations += static_cast<size_t>(std::max(0, opt.get_numevals()));

      result.exitReason = mapNloptResultToExitReason(nloptRes, ctx.interrupted);
      if (ctx.interrupted) {
        wasInterrupted = true;
        break;
      }
    }

    // NLopt's tolerances are on the step size and energy change, which can be
    // tiny far from equilibrium, hence, check the forces
    const ForceBalance balance = evaluateForceBalance(
      net, u, forceEvaluator, this->config.maxRelativeResidual, is2D);
    if (!(balance.residual <= balance.limit)) {
      // restarting resets the optimizer's internal state, which often helps
      if (!useNewtonCg && result.exitReason != ExitReason::MAX_STEPS &&
          remainingEvaluations() > 0 &&
          balance.residual < 0.9 * previousResidual) {
        previousResidual = balance.residual;
        continue;
      }
      if (this->config.nonConvergenceBehaviour ==
          NonConvergenceBehaviour::THROW) {
        throw std::runtime_error(
          "Nonlinear optimization did not reach mechanical equilibrium: "
          "force residual " +
          std::to_string(balance.residual) + " exceeds " +
          std::to_string(balance.limit) + " after " +
          std::to_string(totalEvaluations) +
          " evaluations. Increase maxNrOfSteps, use another algorithm, or "
          "set nonConvergenceBehaviour to RETURN.");
      }
      // report the failure, but still apply the requested topology changes
      if (result.exitReason != ExitReason::MAX_STEPS) {
        result.exitReason = ExitReason::FAILURE;
      }
    }

    size_t nTopologyChanges = 0;
    if (this->config.simplificationMode !=
          StructureSimplificationMode::NO_SIMPLIFICATION ||
        this->config.springBreakingLength > 0.0) {
      nTopologyChanges = net.simplify(u,
                                      this->config.simplificationMode,
                                      this->config.inactiveRemovalCutoff,
                                      is2D,
                                      this->config.springBreakingLength);
      if (nTopologyChanges > 0) {
        net.validate(u);
      }
    }

    if (nTopologyChanges == 0) {
      break;
    }
    evalsAtRoundStart = totalEvaluations;
    previousResidual = std::numeric_limits<double>::infinity();
  } while (net.nrOfStrands > 0 && net.nrOfLinks > 0 && net.nrOfSprings > 0);

  net.validate(u);
  result.nrOfIterations = totalEvaluations;

  if (wasInterrupted) {
    result.exitReason = ExitReason::INTERRUPT;
    if (callbacks.cleanupInterrupt) {
      callbacks.cleanupInterrupt();
    }
  } else if (result.exitReason == ExitReason::UNSET) {
    result.exitReason = ExitReason::X_TOLERANCE;
  }

  if (net.nrOfLinks == 0 || net.nrOfSprings == 0) {
    result.energy = 0.0;
    result.residual = 0.0;
  } else {
    Eigen::VectorXd gradVec(static_cast<Eigen::Index>(3 * net.nrOfLinks));
    const Eigen::VectorXd springVectors = net.evaluateSpringVectors(u, is2D);
    result.energy = forceEvaluator.evaluateNetworkEnergyAndGradient(
      net, springVectors, is2D, gradVec.data());
    result.residual = gradVec.norm();
  }

  return result;
}

} // namespace pylimer_tools::sim::mehp
