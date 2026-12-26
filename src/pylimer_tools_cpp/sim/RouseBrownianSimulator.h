#ifndef ROUSE_BROWNIAN_SIMULATOR_H
#define ROUSE_BROWNIAN_SIMULATOR_H

#include "../entities/Box.h"
#include "../utils/SparseLDLTSolver.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <random>
#include <vector>

namespace pylimer_tools::entities {
class Universe;
}

namespace pylimer_tools::sim {

/**
 * @brief Available linear solver algorithms for implicit Rouse/Brownian
 * time-stepping.
 */
enum class RouseSolverType
{
  /**
   * DIRECT_LDLT or CONJUGATE_GRADIENT, whichever is estimated to be faster for
   * the topology and the time step, and fits into memory
   */
  AUTO,
  DIRECT_LDLT,
  DIRECT_LLT,
  CONJUGATE_GRADIENT
};

/**
 * @brief How to get free-space coordinates from the wrapped ones of a Universe.
 */
enum class RouseUnwrapMode
{
  /**
   * IMAGE_FLAGS if any image flag of the Universe is non-zero, else
   * BOND_CONTOUR
   */
  AUTO,
  /**
   * Use the image flags. Bonds can have any length, but every bond must be
   * described correctly by the flags of its atoms.
   */
  IMAGE_FLAGS,
  /**
   * Ignore the image flags, and walk along the bonds of each molecule, each
   * bond being the minimum image. Bonds must hence be shorter than half the
   * box.
   */
  BOND_CONTOUR
};

/**
 * @brief Output container for Rouse dynamics simulation runs.
 */
struct RouseSimulationResult
{
  Eigen::VectorXd times{};
  Eigen::VectorXd msd{};
  Eigen::VectorXd msdCenterOfMass{};
  Eigen::VectorXd endToEndCorrelation{};
  std::vector<Eigen::MatrixXd> trajectory{};
};

/**
 * @brief Implicit time-stepping Rouse and Brownian dynamics simulator for
 * polymer chains and general spring networks in free space.
 *
 * Physical model & discretization:
 * - Operates in unbounded 3D free space (\f$\mathbb{R}^3\f$) without periodic
 *   boundary conditions or minimum-image wrapping.
 * - Uses 0-based vertex indexing \f$[0, N - 1]\f$ throughout.
 * - Defaults to reduced units with Boltzmann constant \f$k_B = 1.0\f$ and
 *   diffusion coefficient \f$D = k_B T / \gamma\f$.
 * - Edge weights \f$w_e > 0\f$ in the graph Laplacian \f$L\f$ scale spring
 *   stiffnesses as \f$k_{\mathrm{eff},e} = k w_e\f$.
 * - Advances positions via Backward Euler:
 *   \f$(I + \Delta t (k / \gamma) L)\,\mathbf{r}_{t+\Delta t} = \mathbf{r}_t +
 *   (\Delta t / \gamma)\,\mathbf{F}_{\mathrm{ext}} + \sqrt{2 D \Delta
 *   t}\,\boldsymbol{\xi}_t\f$.
 * - Coordinates \f$x, y, z\f$ advance simultaneously using a single shifted
 *   scalar matrix \f$A = I + \Delta t (k / \gamma) L\f$.
 * - Note on finite-\f$\Delta t\f$ discretization: Backward Euler damps the
 *   stationary variance of normal mode \f$p\f$ (with Laplacian eigenvalue
 *   \f$\lambda_p\f$) by \f$(1 + \Delta t k \lambda_p / (2\gamma))^{-1}\f$;
 *   exact continuous-time equipartition is recovered as \f$\Delta t \to 0\f$.
 */
class RouseBrownianSimulator
{
public:
  /**
   * @brief Construct from 0-based edge lists, friction, spring constant,
   *        temperature, time step, optional node count, and optional edge
   *        weights.
   *
   * Self-loops (\p springFrom[e] == \p springTo[e]) are ignored in the graph
   * Laplacian, while all supplied weights are validated to be finite and
   * strictly positive (\f$k_{\mathrm{eff},e} = k w_e\f$). Operates in free
   * space without periodic boundary conditions.
   *
   * @param springFrom 0-based source vertex indices
   * @param springTo 0-based target vertex indices
   * @param gamma Bead friction coefficient \f$\gamma > 0\f$
   * @param k Base spring constant \f$k > 0\f$
   * @param T Temperature \f$T \ge 0\f$
   * @param dt Integration time step \f$\Delta t > 0\f$
   * @param numNodes Optional node count (inferred from max edge index + 1 if 0)
   * @param weights Optional positive edge weights (empty defaults to 1.0)
   */
  RouseBrownianSimulator(const std::vector<size_t>& springFrom,
                         const std::vector<size_t>& springTo,
                         double gamma = 1.0,
                         double k = 1.0,
                         double T = 1.0,
                         double dt = 0.01,
                         size_t numNodes = 0,
                         const std::vector<double>& weights = {});

  /**
   * @brief Construct from a pre-assembled symmetric sparse graph Laplacian L.
   *
   * Operates in unbounded 3D free space without periodic boundary conditions.
   *
   * @param L Valid symmetric positive-semidefinite graph Laplacian matrix
   * @param gamma Bead friction coefficient \f$\gamma > 0\f$
   * @param k Base spring constant \f$k > 0\f$
   * @param T Temperature \f$T \ge 0\f$
   * @param dt Integration time step \f$\Delta t > 0\f$
   */
  explicit RouseBrownianSimulator(const Eigen::SparseMatrix<double>& L,
                                  double gamma = 1.0,
                                  double k = 1.0,
                                  double T = 1.0,
                                  double dt = 0.01);

  /**
   * @brief Construct from a Universe's atom-bond graph and initial coordinates.
   *
   * Extracts 0-based graph vertex indices and edges (ignoring self-loops).
   * The dynamics run in free space, hence the wrapped coordinates of \p
   * universe have to be unwrapped once, see \c RouseUnwrapMode.
   *
   * Structures that are connected to their own periodic images (percolating
   * networks, box-spanning loops) have no equivalent in free space: some of
   * their bonds start out stretched by about the box length, and contract.
   *
   * @param universe Source polymer Universe
   * @param gamma Bead friction coefficient \f$\gamma > 0\f$
   * @param k Base spring constant \f$k > 0\f$
   * @param T Temperature \f$T \ge 0\f$
   * @param dt Integration time step \f$\Delta t > 0\f$
   * @param unwrapMode How to unwrap the coordinates
   */
  explicit RouseBrownianSimulator(
    const pylimer_tools::entities::Universe& universe,
    double gamma = 1.0,
    double k = 1.0,
    double T = 1.0,
    double dt = 0.01,
    RouseUnwrapMode unwrapMode = RouseUnwrapMode::AUTO);

  RouseBrownianSimulator(const RouseBrownianSimulator&) = delete;
  RouseBrownianSimulator& operator=(const RouseBrownianSimulator&) = delete;
  RouseBrownianSimulator(RouseBrownianSimulator&&) noexcept = default;
  RouseBrownianSimulator& operator=(RouseBrownianSimulator&&) noexcept =
    default;
  ~RouseBrownianSimulator() = default;

  // Factory methods

  /**
   * @brief Create a simulator from a pre-assembled sparse graph Laplacian L.
   */
  static RouseBrownianSimulator fromMatrix(const Eigen::SparseMatrix<double>& L,
                                           double gamma = 1.0,
                                           double k = 1.0,
                                           double T = 1.0,
                                           double dt = 0.01);

  /**
   * @brief Create a simulator from a Universe's 0-based bond graph and
   *        unwrapped coordinates.
   */
  static RouseBrownianSimulator fromUniverse(
    const pylimer_tools::entities::Universe& universe,
    double gamma = 1.0,
    double k = 1.0,
    double T = 1.0,
    double dt = 0.01,
    RouseUnwrapMode unwrapMode = RouseUnwrapMode::AUTO);

  /**
   * @brief Create a free-space linear Rouse chain of \p numNodes beads.
   */
  static RouseBrownianSimulator createLinearChain(size_t numNodes,
                                                  double gamma = 1.0,
                                                  double k = 1.0,
                                                  double T = 1.0,
                                                  double dt = 0.01);

  /**
   * @brief Create a free-space ring polymer of \p numNodes (\f$\ge 3\f$) beads.
   */
  static RouseBrownianSimulator createRing(size_t numNodes,
                                           double gamma = 1.0,
                                           double k = 1.0,
                                           double T = 1.0,
                                           double dt = 0.01);

  /**
   * @brief Create a free-space complete graph \f$K_N\f$ of \p numNodes
   *        (\f$\ge 2\f$) beads.
   */
  static RouseBrownianSimulator createComplete(size_t numNodes,
                                               double gamma = 1.0,
                                               double k = 1.0,
                                               double T = 1.0,
                                               double dt = 0.01);

  /**
   * @brief Create a free-space star polymer with \p numArms (\f$\ge 2\f$) arms
   *        of \p armLength (\f$\ge 1\f$) bonds each.
   */
  static RouseBrownianSimulator createStar(size_t numArms,
                                           size_t armLength = 1,
                                           double gamma = 1.0,
                                           double k = 1.0,
                                           double T = 1.0,
                                           double dt = 0.01);

  // Parameter getters

  /**
   * @brief Return the number of beads (nodes) \f$N\f$ in the system.
   */
  size_t getNrOfNodes() const { return static_cast<size_t>(numNodes_); }

  /**
   * @brief Return the bead friction coefficient \f$\gamma\f$.
   */
  double getGamma() const { return gamma_; }

  /**
   * @brief Return the base spring constant \f$k\f$.
   */
  double getK() const { return k_; }

  /**
   * @brief Return the temperature \f$T\f$.
   */
  double getTemperature() const { return T_; }

  /**
   * @brief Return the integration time step \f$\Delta t\f$.
   */
  double getDt() const { return dt_; }

  /**
   * @brief Return the Boltzmann constant \f$k_B\f$ (defaults to 1.0).
   */
  double getKB() const { return kB_; }

  /**
   * @brief Return the single-bead free diffusion coefficient
   *        \f$D = (k_B T) / \gamma\f$.
   */
  double getDiffusionCoefficient() const { return (kB_ * T_) / gamma_; }

  /**
   * @brief Return the currently selected linear solver algorithm (possibly
   *        \c RouseSolverType::AUTO).
   */
  RouseSolverType getSolverType() const { return solverType_; }

  /**
   * @brief Return the linear solver algorithm that is used with the current
   *        parameters, i.e., with \c RouseSolverType::AUTO resolved.
   */
  RouseSolverType getEffectiveSolverType() const;

  /**
   * @brief Return the relative residual tolerance for Conjugate Gradient
   *        solves (defaults to 1e-10).
   */
  double getCGTolerance() const { return cgTolerance_; }

  /**
   * @brief Return the maximum iteration limit for Conjugate Gradient solves
   *        (defaults to \f$2 N\f$, Eigen's default, when not explicitly set).
   */
  Eigen::Index getCGMaxIterations() const
  {
    return (cgMaxIterations_ > 0) ? cgMaxIterations_ : (2 * numNodes_);
  }

  // Parameter setters

  /**
   * @brief Atomically validate and update \p gamma, \p k, \p T, and \p dt,
   *        rebuilding the shifted system matrix \f$A\f$ if needed.
   */
  void setParameters(double gamma, double k, double T, double dt);

  /**
   * @brief Set the bead friction coefficient \f$\gamma > 0\f$.
   */
  void setGamma(double gamma);

  /**
   * @brief Set the base spring constant \f$k > 0\f$.
   */
  void setK(double k);

  /**
   * @brief Set the temperature \f$T \ge 0\f$.
   */
  void setTemperature(double T);

  /**
   * @brief Set the integration time step \f$\Delta t > 0\f$.
   */
  void setDt(double dt);

  /**
   * @brief Set the Boltzmann constant \f$k_B > 0\f$ (defaults to 1.0).
   */
  void setKB(double kB);

  /**
   * @brief Select the linear solver algorithm, freeing any inactive solver
   *        factorizations and buffers immediately.
   */
  void setSolverType(RouseSolverType type);

  /**
   * @brief Set the relative residual tolerance (\f$> 0\f$) used when
   *        solving with \c RouseSolverType::CONJUGATE_GRADIENT.
   */
  void setCGTolerance(double tol);

  /**
   * @brief Set the maximum iteration count (\f$\ge 1\f$) used when
   *        solving with \c RouseSolverType::CONJUGATE_GRADIENT.
   */
  void setCGMaxIterations(Eigen::Index maxIter);

  /**
   * @brief Set a function to call regularly between two steps (about every 64
   *        steps, more often for large systems).
   *
   * It can throw to abort the time-stepping, after which the simulator holds
   * the state of the last completed step.
   */
  void setPollCallback(std::function<void()> callback);

  /**
   * @brief Seed the internal Mersenne Twister RNG and reset its normal
   *        distribution state for reproducible trajectories.
   */
  void setSeed(uint64_t seed);

  // Position management (N x 3 matrix or 3N vector)

  /**
   * @brief Set bead coordinates from an \f$(N, 3)\f$ matrix of finite values.
   */
  void setPositions(const Eigen::MatrixXd& positions);

  /**
   * @brief Set bead coordinates from a flattened \f$3N\f$ vector.
   *
   * @param r Flattened coordinates of length \f$3N\f$
   * @param interleaved If true, \f$[x_0, y_0, z_0, \dots]\f$; otherwise
   *        \f$[x_0 \dots x_{N-1}, y_0 \dots y_{N-1}, z_0 \dots z_{N-1}]\f$
   */
  void setPositionsFlattened(const Eigen::VectorXd& r, bool interleaved = true);

  /**
   * @brief Return a const reference to the current \f$(N, 3)\f$ position
   *        matrix.
   */
  const Eigen::MatrixXd& getPositions() const { return positions_; }

  /**
   * @brief Return bead coordinates as a flattened \f$3N\f$ vector.
   *
   * @param interleaved If true, \f$[x_0, y_0, z_0, \dots]\f$; otherwise
   *        blocked by coordinate axis
   */
  Eigen::VectorXd getPositionsFlattened(bool interleaved = true) const;

  /**
   * @brief Place beads linearly at \f$i \cdot \mathrm{bondLength}\f$ along the
   *        specified Cartesian axis (\c Axis::X, \c Axis::Y, or \c Axis::Z).
   */
  void initializeLinearPositions(
    double bondLength = 1.0,
    pylimer_tools::entities::Axis axis = pylimer_tools::entities::Axis::X);

  /**
   * @brief Initialize bead coordinates as a 3D unit-step random walk scaled
   *        by \p bondLength.
   */
  void initializeRandomWalk(double bondLength = 1.0, uint64_t seed = 42);

  // Access system matrices

  /**
   * @brief Return the assembled sparse scalar graph Laplacian \f$L\f$.
   */
  const Eigen::SparseMatrix<double>& getLaplacian() const { return L_; }

  /**
   * @brief Return the shifted Backward Euler system matrix
   *        \f$A = I + \Delta t (k / \gamma) L\f$.
   */
  const Eigen::SparseMatrix<double>& getShiftedMatrix() const { return A_; }

  // Time-stepping methods

  /**
   * @brief Advance the simulation by \p numSteps implicit Brownian steps
   *        (stochastic if \f$T > 0\f$, deterministic if \f$T = 0\f$).
   */
  void step(size_t numSteps = 1);

  /**
   * @brief Advance the simulation by \p numSteps implicit Brownian steps under
   *        constant \f$(N, 3)\f$ external forces.
   */
  void stepWithExternalForces(const Eigen::MatrixXd& forces,
                              size_t numSteps = 1);

  /**
   * @brief Advance the simulation by \p numSteps deterministic Backward Euler
   *        steps (ignoring thermal noise even when \f$T > 0\f$).
   */
  void stepDeterministic(size_t numSteps = 1);

  /**
   * @brief Advance the simulation by \p numSteps deterministic Backward Euler
   *        steps under constant \f$(N, 3)\f$ external forces.
   */
  void stepDeterministicWithExternalForces(const Eigen::MatrixXd& forces,
                                           size_t numSteps = 1);

  // Physical observables at current state

  /**
   * @brief Compute the instantaneous center of mass \f$\mathbf{r}_{\mathrm{CM}}
   *        = \frac{1}{N} \sum_{i=0}^{N-1} \mathbf{r}_i\f$.
   */
  Eigen::Vector3d getCenterOfMass() const;

  /**
   * @brief Compute the end-to-end vector \f$\mathbf{r}_B - \mathbf{r}_A\f$ in
   *        free space for 0-based vertex indices (\p nodeB defaults to
   *        \f$N - 1\f$).
   */
  Eigen::Vector3d getEndToEndVector(
    size_t nodeA = 0,
    std::optional<size_t> nodeB = std::nullopt) const;

  /**
   * @brief Compute the Euclidean end-to-end distance
   *        \f$\|\mathbf{r}_B - \mathbf{r}_A\|_2\f$ for 0-based vertex indices.
   */
  double getEndToEndDistance(size_t nodeA = 0,
                             std::optional<size_t> nodeB = std::nullopt) const;

  /**
   * @brief Compute the instantaneous radius of gyration
   *        \f$R_g = \sqrt{\frac{1}{N}\sum_{i=0}^{N-1} \|\mathbf{r}_i -
   *        \mathbf{r}_{\mathrm{CM}}\|^2}\f$.
   */
  double getRadiusOfGyration() const;

  /**
   * @brief Compute the instantaneous harmonic spring potential energy
   *        \f$U = \frac{1}{2} k \operatorname{Tr}(\mathbf{r}^T L
   * \mathbf{r})\f$.
   */
  double getPotentialEnergy() const;

  // Run simulation and track dynamics

  /**
   * @brief Run \p totalSteps implicit Brownian steps, sampling MSD, center-of-
   *        mass MSD, end-to-end autocorrelation, and optional trajectory
   * frames.
   *
   * @param totalSteps Number of Backward Euler steps to integrate
   * @param sampleInterval Sampling cadence in steps (must be \f$> 0\f$)
   * @param saveTrajectory Whether to record \f$(N, 3)\f$ frames in the result
   * @param endToEndNodeA 0-based start node index for end-to-end correlation
   * @param endToEndNodeB 0-based end node index (defaults to \f$N - 1\f$)
   * @return Populated simulation observables and optional trajectory
   */
  RouseSimulationResult run(size_t totalSteps,
                            size_t sampleInterval = 1,
                            bool saveTrajectory = false,
                            size_t endToEndNodeA = 0,
                            std::optional<size_t> endToEndNodeB = std::nullopt);

  // Trajectory post-processing

  /**
   * @brief Compute bead mean-squared displacement \f$\mathrm{MSD}(t)\f$ from a
   *        recorded trajectory (relative to frame 0 or time-averaged over lag
   *        \f$\tau\f$).
   */
  static Eigen::VectorXd computeMSD(
    const std::vector<Eigen::MatrixXd>& trajectory,
    bool timeAveraged = false);

  /**
   * @brief Compute center-of-mass mean-squared displacement from a recorded
   *        trajectory (relative to frame 0 or time-averaged over lag
   * \f$\tau\f$).
   */
  static Eigen::VectorXd computeCenterOfMassMSD(
    const std::vector<Eigen::MatrixXd>& trajectory,
    bool timeAveraged = false);

  /**
   * @brief Compute normalized end-to-end vector autocorrelation for 0-based
   *        vertices \p nodeA and \p nodeB (defaults to \f$N - 1\f$) from a
   *        recorded trajectory.
   */
  static Eigen::VectorXd computeEndToEndAutocorrelation(
    const std::vector<Eigen::MatrixXd>& trajectory,
    size_t nodeA = 0,
    std::optional<size_t> nodeB = std::nullopt,
    bool timeAveraged = false);

private:
  Eigen::Index numNodes_{ 0 };
  double gamma_{ 1.0 };
  double k_{ 1.0 };
  double T_{ 1.0 };
  double dt_{ 0.01 };
  double kB_{ 1.0 };
  RouseSolverType solverType_{ RouseSolverType::AUTO };
  double cgTolerance_{ 1e-10 };
  Eigen::Index cgMaxIterations_{ -1 };

  Eigen::SparseMatrix<double> L_{};
  Eigen::SparseMatrix<double> A_{};
  Eigen::MatrixXd positions_{};
  Eigen::MatrixXd rhsBuffer_{};
  Eigen::MatrixXd cgSolutionBuffer_{};

  mutable std::unique_ptr<pylimer_tools::utils::SparseLDLTSolver> ldltSolver_{
    nullptr
  };
  mutable std::unique_ptr<Eigen::SimplicialLLT<Eigen::SparseMatrix<double>>>
    lltSolver_{ nullptr };
  mutable bool solverFactorized_{ false };

  /** Depends on the topology only, hence is kept when parameters change */
  mutable std::optional<pylimer_tools::utils::CholeskyCost> factorizationCost_{
    std::nullopt
  };
  mutable bool factorizationAnalyzed_{ false };

  std::function<void()> pollCallback_{};
  size_t stepsSincePoll_{ 0 };

  std::mt19937_64 rng_{ 42 };
  std::normal_distribution<double> normalDist_{ 0.0, 1.0 };

  static void validateSimulationParameters(double gamma,
                                           double k,
                                           double T,
                                           double dt);
  void initializeFromEdges(const std::vector<size_t>& springFrom,
                           const std::vector<size_t>& springTo,
                           size_t numNodes,
                           const std::vector<double>& weights);
  void updateShiftedMatrixAndFactorization();
  void analyzeFactorization() const;
  RouseSolverType chooseSolverType() const;
  void pollIfDue();
  void ensureFactorized() const;
  void solveShiftedRHS(const Eigen::MatrixXd& rhs, Eigen::MatrixXd& result);
  void stepImpl(size_t numSteps,
                bool stochastic,
                const Eigen::MatrixXd* externalForces);
};

} // namespace pylimer_tools::sim

#endif // ROUSE_BROWNIAN_SIMULATOR_H
