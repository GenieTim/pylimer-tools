#ifndef NORMAL_MODE_ANALYZER_H
#define NORMAL_MODE_ANALYZER_H

#include "../utils/CerealUtils.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <array>
#include <cstdint>
#ifdef CEREALIZABLE
#include <cereal/access.hpp>
#endif
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace pylimer_tools::entities {
class Universe;
}

namespace pylimer_tools::calc {

#define NORMAL_MODE_SOLVERS                                                    \
  X(AUTO, "Auto")                                                              \
  X(DENSE_LAPACK, "Dense LAPACK")                                              \
  X(DENSE_EIGEN, "Dense Eigen")                                                \
  X(SPARSE_SLICING, "Sparse Slicing")                                          \
  X(AMG_LOBPCG, "AMG LOBPCG")                                                  \
  X(CUDA, "CUDA GPU")

/**
 * @brief Available exact eigenvalue solver algorithms for normal mode analysis.
 */
enum class NormalModeSolver
{
#define X(e, s) e,
  NORMAL_MODE_SOLVERS
#undef X
};

inline constexpr auto NormalModeSolverNames = std::to_array<std::string_view>({
#define X(e, s) s,
  NORMAL_MODE_SOLVERS
#undef X
});

inline constexpr auto allNormalModeSolvers = std::to_array<NormalModeSolver>({
#define X(e, s) NormalModeSolver::e,
  NORMAL_MODE_SOLVERS
#undef X
});

#define COMPUTE_BACKENDS                                                       \
  X(AUTO, "Auto")                                                              \
  X(CPU, "CPU")                                                                \
  X(METAL, "Metal")

/**
 * @brief Hardware compute backend for spectral approximations.
 */
enum class ComputeBackend
{
#define X(e, s) e,
  COMPUTE_BACKENDS
#undef X
};

/**
 * @brief Jackson damping factors $g_0 \dots g_{M-1}$ of the Kernel Polynomial
 * Method.
 */
Eigen::VectorXd
computeJacksonKernel(size_t numMoments);

/**
 * @brief Configuration for Stochastic Lanczos Quadrature (SLQ).
 */
struct SLQConfig
{
  size_t numSteps = 200;
  size_t numRandomVectors = 20;
  ComputeBackend backend = ComputeBackend::AUTO;
  uint64_t seed = 42;

  bool operator==(const SLQConfig&) const = default;
};

/**
 * @brief Configuration for Hybrid exact low-mode + deflated SLQ approximation.
 */
struct HybridConfig
{
  size_t numSteps = 200;
  size_t numRandomVectors = 20;
  /**
   * Number of the smallest non-zero modes, taken over all components with more
   * than 64 nodes together, which are computed exactly and deflated. Smaller
   * components are always solved completely.
   */
  size_t numExactLowModes = 100;
  ComputeBackend backend = ComputeBackend::AUTO;
  uint64_t seed = 42;

  bool operator==(const HybridConfig&) const = default;
};

/**
 * @brief Configuration for Kernel Polynomial Method (KPM) spectral
 *        approximation.
 */
struct KPMConfig
{
  size_t numMoments = 1024;
  size_t numRandomVectors = 20;
  size_t numQuadraturePoints = 2048;
  size_t batchSize = 4;
  ComputeBackend backend = ComputeBackend::AUTO;
  uint64_t seed = 42;

  bool operator==(const KPMConfig&) const = default;
};

/**
 * @brief Immutable value object representing a discrete or quadrature-weighted
 *        normal mode spectrum $\{(\lambda_i, w_i)\}$ and optional eigenvectors.
 *
 * Evaluates viscoelastic observables ($G(t)$, $G'(\omega)$, $G''(\omega)$)
 * uniformly across exact, sparse, SLQ, Hybrid, and KPM spectra.
 *
 * The observables are reduced Rouse sums over the modes with $\lambda_i > 0$.
 * With $L = K \hat{L}$ the spring constant matrix, $\lambda_i$ the eigenvalues
 * of $\hat{L}$ and $\zeta$ the friction coefficient per node, time and angular
 * frequency are measured in units of $\tau_0 = \zeta / K$ and $1/\tau_0$
 * ($t = t_{phys} / \tau_0$, $\omega = \omega_{phys} \tau_0$), and
 *
 * $G(t) = \sum_i w_i e^{-2 \lambda_i t}$,
 * $G'(\omega) = \sum_i w_i x_i^2 / (1 + x_i^2)$,
 * $G''(\omega) = \sum_i w_i x_i / (1 + x_i^2)$ with
 * $x_i = \omega / (2 \lambda_i)$.
 *
 * A modulus in physical units is $k_B T / V$ times these sums ($V$ being the
 * volume of the system). The sums contain the relaxation of fluctuations only:
 * $G'(\omega \to 0) \to 0$ also for a percolated network. Add the
 * equilibrium modulus $G_{eq}$ of the network (e.g. from MEHPSimulator) to
 * obtain the total storage modulus,
 * $G'_{total} = G_{eq} + (k_B T / V) G'(\omega \tau_0)$.
 */
class NormalModeSpectrum
{
public:
  /**
   * @brief Construct a NormalModeSpectrum from eigenvalues, optional weights,
   *        and optional eigenvectors.
   *
   * @param eigenvalues Vector of eigenvalues $\lambda_i$
   * @param weights Optional quadrature weights $w_i$ (defaults to all 1.0)
   * @param eigenvectors Optional eigenvector matrix (columns correspond to
   * modes)
   * @param isComplete Whether this represents the full spectrum of the system
   * @param zeroTolerance Optional absolute tolerance below which eigenvalues
   *                      are clamped to zero. When omitted, defaults to
   *                      ``1e-12 * max_i(|lambda_i|)`` (or ``1e-12`` if all
   *                      eigenvalues are zero).
   */
  explicit NormalModeSpectrum(
    Eigen::VectorXd eigenvalues,
    std::optional<Eigen::VectorXd> weights = std::nullopt,
    std::optional<Eigen::MatrixXd> eigenvectors = std::nullopt,
    bool isComplete = true,
    std::optional<double> zeroTolerance = std::nullopt);

  const Eigen::VectorXd& getEigenvalues() const;
  const Eigen::VectorXd& getWeights() const;
  std::optional<Eigen::MatrixXd> getEigenvectors() const;
  bool isComplete() const;
  size_t getNumModes() const;
  size_t getNumZeroModes() const;

  /**
   * @brief Evaluate stress autocorrelation $G(t) = \sum_i w_i e^{-2\lambda_i
   * t}$.
   */
  Eigen::ArrayXd stressAutocorrelation(
    const Eigen::Ref<const Eigen::ArrayXd>& t) const;

  /**
   * @brief Evaluate storage modulus $G'(\omega)$.
   */
  Eigen::ArrayXd storageModulus(
    const Eigen::Ref<const Eigen::ArrayXd>& omega) const;

  /**
   * @brief Evaluate loss modulus $G''(\omega)$.
   */
  Eigen::ArrayXd lossModulus(
    const Eigen::Ref<const Eigen::ArrayXd>& omega) const;

  /**
   * @brief Evaluate both storage and loss moduli $(G'(\omega), G''(\omega))$
   *        in a single pass over the spectrum.
   */
  std::pair<Eigen::ArrayXd, Eigen::ArrayXd> moduli(
    const Eigen::Ref<const Eigen::ArrayXd>& omega) const;

#ifdef CEREALIZABLE
  static NormalModeSpectrum fromString(std::string in)
  {
    NormalModeSpectrum s;
    pylimer_tools::utils::deserializeFromString(s, in);
    return s;
  }
#endif

private:
  Eigen::VectorXd eigenvalues_;
  Eigen::VectorXd weights_;
  bool hasEigenvectors_ = false;
  Eigen::MatrixXd eigenvectors_;
  bool isComplete_ = true;

  std::pair<Eigen::ArrayXd, Eigen::ArrayXd> evaluateModuli(
    const Eigen::Ref<const Eigen::ArrayXd>& omega,
    bool computeStorage,
    bool computeLoss) const;

  NormalModeSpectrum() = default;
#ifdef CEREALIZABLE
  friend class cereal::access;
  template<class Archive>
  void serialize(Archive& ar)
  {
    ar(eigenvalues_, weights_, hasEigenvectors_, eigenvectors_, isComplete_);
  }
#endif
};

/**
 * @brief Stateless graph Laplacian builder and normal mode solver entry point.
 *
 * Holds the assembled connectivity (Laplacian) matrix and dispatches exact or
 * approximate spectral solvers that return immutable NormalModeSpectrum
 * objects.
 */
class NormalModeAnalyzer
{
public:
  /**
   * @brief Construct from spring/bond edge lists and optional spring weights.
   *
   * @param springFrom Starting node indices for springs/bonds
   * @param springTo Ending node indices for springs/bonds
   * @param weights Per-spring weights (empty defaults to unit weight 1.0)
   * @param numNodes Total number of nodes, to include isolated vertices
   * (deduced from the springs if 0)
   */
  NormalModeAnalyzer(const std::vector<size_t>& springFrom,
                     const std::vector<size_t>& springTo,
                     const std::vector<double>& weights = {},
                     size_t numNodes = 0);

  /**
   * @brief Construct directly from a square sparse Laplacian / connectivity
   * matrix.
   *
   * The matrix must be symmetric and finite. Its rows need not sum to zero
   * (e.g. for pinned or tethered nodes).
   */
  static NormalModeAnalyzer fromMatrix(
    const Eigen::SparseMatrix<double>& matrix);

  /**
   * @brief Construct from a Universe's atom-bond graph.
   *
   * @param universe The universe, whose bonds are springs of unit weight
   * @param entanglements Additional unit springs between pairs of atoms, given
   * by their atom IDs (not vertex indices), e.g.
   * AtomPairEntanglements::pairsOfAtoms. The universe is not modified.
   */
  static NormalModeAnalyzer fromUniverse(
    const pylimer_tools::entities::Universe& universe,
    const std::vector<std::pair<size_t, size_t>>& entanglements = {});

  size_t getSize() const
  {
    return static_cast<size_t>(assembledConnectivityMatrix_.rows());
  }

  const Eigen::SparseMatrix<double>& getMatrix() const
  {
    return assembledConnectivityMatrix_;
  }

  /**
   * @brief Count the connected components of the connectivity matrix.
   *
   * Each component whose rows sum to zero contributes one zero mode; pinned or
   * tethered components have none.
   */
  size_t getNumConnectedComponents() const;

  /**
   * @brief Compute exact eigenvalues (and optionally eigenvectors) and return
   *        an immutable NormalModeSpectrum.
   *
   * @param solver Exact solver algorithm (AUTO, DENSE_LAPACK, DENSE_EIGEN,
   *               SPARSE_SLICING, AMG_LOBPCG, or CUDA). When numModes < matrix
   *               size, only AUTO (AMG_LOBPCG for large sparse systems,
   *               Spectra shift-invert otherwise) and AMG_LOBPCG are possible.
   *               A full spectrum from AMG_LOBPCG is limited to 256 nodes per
   *               solved matrix. CUDA requires a build with USE_CUDA.
   *               Impossible requests throw std::invalid_argument.
   * @param computeEigenvectors Whether to compute and store eigenvectors
   * @param decomposeComponents Whether to decompose into connected components.
   *                            Ignored when numModes < matrix size.
   * @param numModes Optional number of smallest eigenvalues to compute via
   *                 sparse eigensolver (if omitted or equal to matrix size,
   *                 computes full spectrum)
   */
  NormalModeSpectrum solveExact(
    NormalModeSolver solver = NormalModeSolver::AUTO,
    bool computeEigenvectors = false,
    bool decomposeComponents = true,
    std::optional<size_t> numModes = std::nullopt) const;

  /**
   * @brief Compute an approximate spectrum using HybridConfig().
   *
   *        Combines exact dense solves for small components (<= 64 nodes),
   *        exact analytical solves for unit-weight chains and rings, exact
   *        float64 shift-invert deflation of the lowest modes on larger
   *        components, and deflated SLQ for the remaining bulk spectrum.
   *        Above about 2.7e6 nodes, fewer than the default number of low modes
   *        are computed exactly, to limit the memory to a few GB.
   *        Pass SLQConfig or KPMConfig explicitly when only the bulk /
   *        high-frequency spectrum is needed (for pure SLQ, use
   *        ComputeBackend::CPU to resolve very slow modes).
   */
  NormalModeSpectrum solveApprox() const;

  /**
   * @brief Compute an approximate spectrum using Stochastic Lanczos Quadrature.
   */
  NormalModeSpectrum solveApprox(const SLQConfig& config) const;

  /**
   * @brief Compute an approximate spectrum using Hybrid exact low-modes + SLQ.
   */
  NormalModeSpectrum solveApprox(const HybridConfig& config) const;

  /**
   * @brief Compute an approximate spectrum using the Kernel Polynomial Method.
   */
  NormalModeSpectrum solveApprox(const KPMConfig& config) const;

  /**
   * @brief Compute Jackson-damped Chebyshev moments using KPM.
   *
   * Throws std::runtime_error if the moments are not finite.
   */
  Eigen::VectorXd chebyshevMoments(const KPMConfig& config = KPMConfig{}) const;

  /**
   * @brief Compute continuous density of states (DOS) on lambdaGrid using KPM.
   */
  Eigen::ArrayXd densityOfStates(
    const Eigen::Ref<const Eigen::ArrayXd>& lambdaGrid,
    const KPMConfig& config = KPMConfig{}) const;

  /**
   * @brief Evaluate the Chebyshev series
   *        $S[k] = \mu_0 + 2 \sum_{m=1}^{M-1} \mu_m \cos(m \theta_k)$ at
   *        quadrature angles $\theta_k = (k + 0.5) \pi / Q$ for $k = 0 \dots
   * Q-1$ in $O(Q \log Q)$ via DCT-III.
   */
  static Eigen::ArrayXd evaluateChebyshevSumAtQuadratureNodes(
    const Eigen::VectorXd& mu,
    size_t numQuadraturePoints);
#ifdef CEREALIZABLE
  static NormalModeAnalyzer fromString(std::string in)
  {
    NormalModeAnalyzer n;
    pylimer_tools::utils::deserializeFromString(n, in);
    return n;
  }
#endif

private:
  Eigen::SparseMatrix<double> assembledConnectivityMatrix_;

  /** Connected components and which of them have a constant zero mode. */
  struct NullSpace
  {
    std::vector<std::vector<size_t>> components;
    std::vector<size_t> labels;
    std::vector<char> isFloating;
    size_t numZeroModes = 0;

    /** Removes the constant mode of every floating component from `v`. */
    void project(Eigen::Ref<Eigen::VectorXd> v) const;
  };

  /** An exactly computed mode, stored for the nodes of its component only. */
  struct DeflatedMode
  {
    double eigenvalue;
    size_t component;
    Eigen::VectorXd vector;
  };

  static NullSpace computeNullSpace(const Eigen::SparseMatrix<double>& mat);

  static void solveMatrix(const Eigen::SparseMatrix<double>& mat,
                          NormalModeSolver solver,
                          bool includeEigenvectors,
                          Eigen::VectorXd& outEvals,
                          Eigen::MatrixXd& outEvecs);

  static void computeAllEigenvaluesDense(const Eigen::SparseMatrix<double>& mat,
                                         bool includeEigenvectors,
                                         bool forceEigenSolver,
                                         Eigen::VectorXd& outEvals,
                                         Eigen::MatrixXd& outEvecs);

  static void computeAllEigenvaluesSparseSlicing(
    const Eigen::SparseMatrix<double>& mat,
    bool includeEigenvectors,
    Eigen::VectorXd& outEvals,
    Eigen::MatrixXd& outEvecs);

  static void computeAllEigenvaluesCUDA(const Eigen::SparseMatrix<double>& mat,
                                        bool includeEigenvectors,
                                        Eigen::VectorXd& outEvals,
                                        Eigen::MatrixXd& outEvecs);

  static void computeLowestEigenpairs(const Eigen::SparseMatrix<double>& mat,
                                      size_t nrOfEigenvalues,
                                      NormalModeSolver solver,
                                      bool includeEigenvectors,
                                      Eigen::VectorXd& outEvals,
                                      Eigen::MatrixXd& outEvecs);

  static void solveLowModesAMGLOBPCG(const Eigen::SparseMatrix<double>& mat,
                                     size_t numModes,
                                     bool includeEigenvectors,
                                     Eigen::VectorXd& outEvals,
                                     Eigen::MatrixXd& outEvecs);

  /** Distance of the spectral bounds to -1 and 1 in the scaled interval. */
  static constexpr double kSpectralMargin = 0.01;

  /** Shift and half-width mapping the spectrum into (-1, 1) for KPM. */
  std::pair<double, double> getSpectralScalingParameters() const;

  /**
   * Undamped moments, of the non-zero modes only if `deflate` is given.
   */
  Eigen::VectorXd computeChebyshevMoments(const KPMConfig& config,
                                          const NullSpace* deflate) const;

  Eigen::SparseMatrix<double> extractComponentSubmatrix(
    const std::vector<size_t>& compNodes,
    std::vector<Eigen::Index>& localIdxBuffer,
    std::vector<size_t>* outLocalDeg = nullptr,
    size_t* outNumInternalEdges = nullptr,
    bool* outAllUnitWeights = nullptr) const;

  /**
   * Stochastic Lanczos quadrature over the components flagged in
   * `isComponentActive`, orthogonal to their zero modes and `deflated`.
   */
  void runDeflatedSLQ(size_t numSteps,
                      size_t numRandomVectors,
                      uint64_t seed,
                      const NullSpace& nullSpace,
                      const std::vector<char>& isComponentActive,
                      const std::vector<DeflatedMode>& deflated,
                      ComputeBackend backend,
                      std::vector<double>& lambdaNodes,
                      std::vector<double>& deltaN) const;

  void computeEffectiveSpectrumHybrid(const HybridConfig& config,
                                      std::vector<double>& lambdaNodes,
                                      std::vector<double>& deltaN) const;

  NormalModeAnalyzer() = default;
#ifdef CEREALIZABLE
  friend class cereal::access;
  template<class Archive>
  void serialize(Archive& ar)
  {
    ar(assembledConnectivityMatrix_);
  }
#endif
};

} // namespace pylimer_tools::calc

#endif
