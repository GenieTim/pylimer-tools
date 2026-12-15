#ifndef MEHP_UTILITY_STRUCT_H
#define MEHP_UTILITY_STRUCT_H

#include "../utils/ExtraEigenTypes.h"
#include "../utils/utilityMacros.h"
#include <Eigen/Dense>
#include <array>
#include <cctype>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pylimer_tools::sim::mehp {

/**
 * @brief Number of springs from which element-wise loops are run in
 * parallel; below, thread synchronization costs more than it gains.
 */
inline constexpr Eigen::Index kMinSpringsForOpenMP = 8192;
#define STRUCTURE_SIMPLIFICATION_MODES                                         \
  X(NO_SIMPLIFICATION, "No Simplification")                                    \
  X(X2F_ONLY, "Removal of two-functional crosslinks only")                     \
  X(INACTIVE_ONLY, "Removal of inactive entanglement- and crosslinks only")    \
  X(INACTIVE_THEN_X2F,                                                         \
    "Removal of inactive, and then two-functional entanglement- and "          \
    "crosslinks, "                                                             \
    "one after the other")                                                     \
  X(X1F_X2F_THEN_INACTIVE,                                                     \
    "Removal of one- and twofunctional crosslinks, and then inactive "         \
    "entanglements and crosslinks. Deprecated, use "                           \
    "INACTIVE_THEN_X2F instead")

enum StructureSimplificationMode
{
#define X(e, s) e,
  STRUCTURE_SIMPLIFICATION_MODES
#undef X
};

inline const std::string StructureSimplificationModeNames[] = {
#define X(e, s) s,
  STRUCTURE_SIMPLIFICATION_MODES
#undef X
};

#define LINK_SWAPPING_MODES                                                    \
  X(NO_SWAPPING, "No Swapping")                                                \
  X(SLIPLINKS_ONLY, "Sliplinks only")                                          \
  X(ALL, "All")                                                                \
  X(ALL_CYCLE, "All, restrict to cycles")                                      \
  X(ALL_MC, "All MC")                                                          \
  X(ALL_MC_CYCLE, "All MC, restrict to cycles")                                \
  X(ALL_MC_TRY, "All MC, attempt the move")                                    \
  X(ALL_MC_TRY_CYCLE, "All MC, restrict to cycles, attempt the move")

enum LinkSwappingMode
{
#define X(e, s) e,
  LINK_SWAPPING_MODES
#undef X
};

inline const std::string LinkSwappingModeNames[] = {
#define X(e, s) s,
  LINK_SWAPPING_MODES
#undef X
};

#define EXIT_REASONS                                                           \
  X(UNSET, "Unset")                                                            \
  X(F_TOLERANCE, "F (force) tolerance reached")                                \
  X(X_TOLERANCE, "X (displacement) tolerance reached")                         \
  X(MAX_STEPS, "Maximum number of steps reached")                              \
  X(NO_STEPS_POSSIBLE, "No (more) steps possible")                             \
  X(FAILURE, "Failure")                                                        \
  X(INTERRUPT, "Interrupt")                                                    \
  X(OTHER, "Other")

enum ExitReason
{
#define X(e, s) e,
  EXIT_REASONS
#undef X
};

inline const std::string ExitReasonNames[] = {
#define X(e, s) s,
  EXIT_REASONS
#undef X
};

#define SLE_SOLVERS                                                            \
  X(DEFAULT, "default")                                                        \
  X(AUTO, "auto")                                                              \
  /* direct methods */                                                         \
  X(SIMPLICIAL_LLT, "SimplicialLLT")                                           \
  X(SIMPLICIAL_LDLT, "SimplicialLDLT")                                         \
  X(SPARSE_LU, "SparseLU")                                                     \
  X(SPARSE_QR, "SparseQR")                                                     \
  X(ACCELERATE_LLT, "AccelerateLLT")                                           \
  X(ACCELERATE_LDLT, "AccelerateLDLT")                                         \
  /* iterative methods */                                                      \
  X(CONJUGATE_GRADIENT, "ConjugateGradient")                                   \
  X(CONJUGATE_GRADIENT_DIAGONALIZED,                                           \
    "ConjugateGradient, DiagonalPreconditioner")                               \
  X(CONJUGATE_GRADIENT_IDENTITY, "ConjugateGradient, IdentityPreconditioner")  \
  X(CONJUGATE_GRADIENT_INCOMPLETE_CHOLESKY,                                    \
    "ConjugateGradient, IncompleteCholeskyPreconditioner")                     \
  X(LEAST_SQUARES_CONJUGATE_GRADIENT, "LeastSquaresConjugateGradient")         \
  X(LEAST_SQUARES_CONJUGATE_GRADIENT_DIAGONALIZED,                             \
    "LeastSquaresConjugateGradient, DiagonalPreconditioner")                   \
  X(LEAST_SQUARES_CONJUGATE_GRADIENT_IDENTITY,                                 \
    "LeastSquaresConjugateGradient, IdentityPreconditioner")                   \
  X(BICGSTAB, "BiCGSTAB")                                                      \
  X(BICGSTAB_DIAGONALIZED, "BiCGSTAB, DiagonalPreconditioner")                 \
  X(BICGSTAB_IDENTITY, "BiCGSTAB, IdentityPreconditioner")                     \
  X(BICGSTAB_INCOMPLETE_LU, "BiCGSTAB, IncompleteLUTPreconditioner")           \
  X(GRADIENT_DESCENT, "GradientDescent")                                       \
  X(GRADIENT_DESCENT_BARZILAI_BORWEIN_SHORT,                                   \
    "GradientDescent (Barzilai-Borwein method, short time-step)")              \
  X(GRADIENT_DESCENT_BARZILAI_BORWEIN_LONG,                                    \
    "GradientDescent (Barzilai-Borwein method, long time-step)")               \
  X(GRADIENT_DESCENT_BARZILAI_BORWEIN_MOMENTUM,                                \
    "GradientDescent (Barzilai-Borwein & heavy ball method, selective "        \
    "time-step)")                                                              \
  X(AMG_PCG, "AMG Preconditioned Conjugate Gradient")                          \
  X(METAL_CG, "Metal Conjugate Gradient (GPU)")

enum SLESolver
{
#define X(e, s) e,
  SLE_SOLVERS
#undef X
};

inline const std::string SLESolverNames[] = {
#define X(e, s) s,
  SLE_SOLVERS
#undef X
};

inline const SLESolver allSLESolvers[] = {
#define X(e, s) SLESolver::e,
  SLE_SOLVERS
#undef X
};

/**
 * @brief Representation of topological entanglements in an MEHP network.
 */
enum class EntanglementMode
{
  NONE,         ///< Phantom network (crosslinks only)
  MERGED_LINKS, ///< Entanglement links lie directly on strand contour (no extra
                ///< spring)
  SPRING        ///< Entangled beads coupled by compliant Hookean spring
                ///< (springIsEntanglement[s] == true)
};

/**
 * @brief Mobility of entanglement links along polymer strands.
 */
enum class SlipMode
{
  FIXED,  ///< Entanglement links remain fixed at initial strand positions
  SLIDING ///< Entanglement links can slide along polymer strands
};

/**
 * @brief Coordinate/partition update strategy for slip-link relaxation.
 */
enum class SlipLinkRelaxationMethod
{
  GAUSS_SEIDEL,         ///< Gauss-Seidel local mean-position & partition sweeps
  ANDERSON_ACCELERATED, ///< Anderson-accelerated (DIIS) fixed-point relaxation
  ALTERNATING_AMG ///< Alternating SA-AMG global coordinate solves and partition
                  ///< updates
};

/**
 * @brief What an MEHPSolver does if it stops without reaching mechanical
 * equilibrium.
 */
enum class NonConvergenceBehaviour
{
  THROW, ///< Raise std::runtime_error
  RETURN ///< Return, reporting the failure in the exit reason
};

/**
 * @brief Algorithms for nonlinear MEHP force relaxation.
 */
enum class NonlinearSolverAlgorithm
{
  NEWTON_CG, ///< Matrix-free 3x3 block-Jacobi preconditioned Newton-CG
  // all others are provided by NLopt
  LD_MMA,
  LD_LBFGS,
  LD_SLSQP,
  LD_TNEWTON,
  LD_TNEWTON_RESTART,
  LD_TNEWTON_PRECOND,
  LD_TNEWTON_PRECOND_RESTART,
  LD_VAR1,
  LD_VAR2,
  LN_SBPLX,
  LN_BOBYQA,
  LN_NELDERMEAD,
  LN_COBYLA,
  LN_NEWUOA,
  LN_NEWUOA_BOUND,
  LN_PRAXIS,
  GN_DIRECT,
  GN_CRS2_LM,
  GD_STOGO
};

namespace detail {
  inline constexpr std::
    array<std::pair<NonlinearSolverAlgorithm, std::string_view>, 20>
      kNonlinearSolverAlgorithmNames = { {
        { NonlinearSolverAlgorithm::NEWTON_CG, "NEWTON_CG" },
        { NonlinearSolverAlgorithm::LD_MMA, "LD_MMA" },
        { NonlinearSolverAlgorithm::LD_LBFGS, "LD_LBFGS" },
        { NonlinearSolverAlgorithm::LD_SLSQP, "LD_SLSQP" },
        { NonlinearSolverAlgorithm::LD_TNEWTON, "LD_TNEWTON" },
        { NonlinearSolverAlgorithm::LD_TNEWTON_RESTART, "LD_TNEWTON_RESTART" },
        { NonlinearSolverAlgorithm::LD_TNEWTON_PRECOND, "LD_TNEWTON_PRECOND" },
        { NonlinearSolverAlgorithm::LD_TNEWTON_PRECOND_RESTART,
          "LD_TNEWTON_PRECOND_RESTART" },
        { NonlinearSolverAlgorithm::LD_VAR1, "LD_VAR1" },
        { NonlinearSolverAlgorithm::LD_VAR2, "LD_VAR2" },
        { NonlinearSolverAlgorithm::LN_SBPLX, "LN_SBPLX" },
        { NonlinearSolverAlgorithm::LN_BOBYQA, "LN_BOBYQA" },
        { NonlinearSolverAlgorithm::LN_NELDERMEAD, "LN_NELDERMEAD" },
        { NonlinearSolverAlgorithm::LN_COBYLA, "LN_COBYLA" },
        { NonlinearSolverAlgorithm::LN_NEWUOA, "LN_NEWUOA" },
        { NonlinearSolverAlgorithm::LN_NEWUOA_BOUND, "LN_NEWUOA_BOUND" },
        { NonlinearSolverAlgorithm::LN_PRAXIS, "LN_PRAXIS" },
        { NonlinearSolverAlgorithm::GN_DIRECT, "GN_DIRECT" },
        { NonlinearSolverAlgorithm::GN_CRS2_LM, "GN_CRS2_LM" },
        { NonlinearSolverAlgorithm::GD_STOGO, "GD_STOGO" },
      } };
} // namespace detail

/**
 * @brief Convert an @ref NonlinearSolverAlgorithm enumerator to its canonical
 * string name.
 *
 * @param alg The algorithm enumerator.
 * @return Canonical string representation (e.g. "LD_LBFGS").
 * @throws std::invalid_argument if @p alg is not a valid enumerator.
 */
[[nodiscard]] inline std::string
nonlinearSolverAlgorithmToString(const NonlinearSolverAlgorithm alg)
{
  for (const std::pair<NonlinearSolverAlgorithm, std::string_view>& entry :
       detail::kNonlinearSolverAlgorithmNames) {
    if (entry.first == alg) {
      return std::string(entry.second);
    }
  }
  throw std::invalid_argument(
    "Unknown NonlinearSolverAlgorithm enumerator with integer value " +
    std::to_string(static_cast<int>(alg)) + ".");
}

/**
 * @brief Parse an @ref NonlinearSolverAlgorithm enumerator from a string name.
 *
 * Accepts canonical names (case-insensitive) with an optional "NLOPT_" prefix.
 *
 * @param name Algorithm name string.
 * @return Matching @ref NonlinearSolverAlgorithm enumerator.
 * @throws std::invalid_argument if @p name does not match any supported
 * algorithm.
 */
[[nodiscard]] inline NonlinearSolverAlgorithm
nonlinearSolverAlgorithmFromString(const std::string_view name)
{
  std::string normalized;
  normalized.reserve(name.size());
  for (const char ch : name) {
    normalized.push_back(
      static_cast<char>(std::toupper(static_cast<unsigned char>(ch))));
  }
  constexpr std::string_view nloptPrefix = "NLOPT_";
  std::string_view lookup = normalized;
  if (lookup.starts_with(nloptPrefix)) {
    lookup.remove_prefix(nloptPrefix.size());
  }
  for (const std::pair<NonlinearSolverAlgorithm, std::string_view>& entry :
       detail::kNonlinearSolverAlgorithmNames) {
    if (entry.second == lookup) {
      return entry.first;
    }
  }
  throw std::invalid_argument("Unknown nonlinear solver algorithm: '" +
                              std::string(name) + "'.");
}

/**
 * @brief Metadata describing a spring removed during bond/strand breaking.
 */
struct BrokenSpringInfo
{
  size_t idxA = 0;
  size_t idxB = 0;
  double multiplier = 0.0;

#ifdef CEREALIZABLE
  template<class Archive>
  void serialize(Archive& ar)
  {
    ar(idxA, idxB, multiplier);
  }
#endif
};

// typedef Eigen::Array<Eigen::ArrayXi, Eigen::Dynamic, 1> ArrayXArrayXi;
typedef std::vector<std::vector<size_t>> ArrayXArrayXi;
typedef std::vector<std::set<size_t>> ArrayXArrayXiUnique;
typedef std::vector<std::vector<double>> ArrayXArrayXd;

struct CrosslinkerUniverse
{
  std::vector<int> xlinkTypes;
  std::vector<double> xlinkX;
  std::vector<double> xlinkY;
  std::vector<double> xlinkZ;
  std::vector<std::vector<long int>> strandsOfXlink;
  std::vector<int> xlinkChainId;

  std::vector<long int> strandFrom;
  std::vector<long int> strandTo;
  std::vector<int> beadsInStrand;
  std::vector<int> strandBeadType;
  std::vector<double> beadDistanceInStrand;
  std::vector<double> meanSquaredBeadDistanceInStrand;
  std::vector<uint64_t> strandSeeds;

#ifdef CEREALIZABLE
  template<class Archive>
  void serialize(Archive& ar)
  {
    ar(xlinkTypes,
       xlinkX,
       xlinkY,
       xlinkZ,
       strandsOfXlink,
       xlinkChainId,
       strandFrom,
       strandTo,
       beadsInStrand,
       strandBeadType,
       beadDistanceInStrand,
       meanSquaredBeadDistanceInStrand,
       strandSeeds);
  }
#endif
};
}

#endif
