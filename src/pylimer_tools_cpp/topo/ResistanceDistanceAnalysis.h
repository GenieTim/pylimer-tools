#ifndef RESISTANCE_DISTANCE_ANALYSIS_H
#define RESISTANCE_DISTANCE_ANALYSIS_H

#include "../utils/SparseLDLTSolver.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <cstddef>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

namespace pylimer_tools::entities {
class Universe;
}

namespace pylimer_tools::topo {

/**
 * @brief Analysis of topological resistance distances, Kirchhoff index,
 *        and random-walk commute times on graph Laplacians.
 */
class ResistanceDistanceAnalysis
{
public:
  /// number of right-hand sides solved at once; small values are the fastest
  static constexpr size_t DEFAULT_CHUNK_SIZE = 8;

  /**
   * @brief Construct from edge lists (springFrom, springTo), optional edge
   * weights, and optional number of nodes.
   *
   * @param springFrom Source node indices of edges
   * @param springTo Target node indices of edges
   * @param weights Optional weights (spring constants) of edges (defaults
   * to 1.0)
   * @param numNodes Optional total number of nodes (deduced if 0)
   */
  ResistanceDistanceAnalysis(const std::vector<size_t>& springFrom,
                             const std::vector<size_t>& springTo,
                             const std::vector<double>& weights = {},
                             size_t numNodes = 0);

  /**
   * @brief Construct from pre-assembled sparse scalar graph Laplacian matrix L.
   *
   * @param L Symmetric positive semidefinite graph Laplacian matrix
   */
  explicit ResistanceDistanceAnalysis(const Eigen::SparseMatrix<double>& L);

  /**
   * @brief Construct from a Universe's atom-bond graph.
   *
   * @param universe Universe instance
   */
  explicit ResistanceDistanceAnalysis(
    const pylimer_tools::entities::Universe& universe);

  // Factory methods
  static ResistanceDistanceAnalysis fromMatrix(
    const Eigen::SparseMatrix<double>& L);
  static ResistanceDistanceAnalysis fromUniverse(
    const pylimer_tools::entities::Universe& universe);
  static ResistanceDistanceAnalysis createLinearChain(size_t numNodes);
  static ResistanceDistanceAnalysis createRing(size_t numNodes);
  static ResistanceDistanceAnalysis createComplete(size_t numNodes);
  static ResistanceDistanceAnalysis createStar(size_t numArms,
                                               size_t armLength = 1);

  // Graph topology queries
  size_t getNrOfNodes() const { return numNodes_; }
  size_t getNrOfEdges() const { return numEdges_; }
  double getTotalEdgeWeight() const { return totalWeight_; }
  bool isConnected() const { return connectedComponents_.size() <= 1; }
  size_t getNrOfConnectedComponents() const
  {
    return connectedComponents_.size();
  }
  const std::vector<std::vector<size_t>>& getConnectedComponents() const
  {
    return connectedComponents_;
  }

  const Eigen::SparseMatrix<double>& getLaplacian() const { return L_; }
  const Eigen::SparseMatrix<double>& getPinnedLaplacian() const
  {
    ensureFactorized();
    return L_pinned_;
  }

  /**
   * @brief Compute effective resistance between a single pair of nodes (i, j).
   *
   * Solves L v = (e_i - e_j) with a reference node pinned to 0.
   *
   * @param i First node index
   * @param j Second node index
   * @return Effective resistance R_ij >= 0. Returns infinity if i and j belong
   *         to different connected components.
   */
  double computeEffectiveResistance(size_t i, size_t j) const;

  /**
   * @brief Compute effective resistance for a batch of B pairs using chunked
   *        Multi-RHS linear solves:
   *        L [v_1, ..., v_c] = [b_1, ..., b_c].
   *
   * @param pairs Vector of (i, j) node index pairs
   * @param chunkSize Number of columns to solve per chunk
   * @return Vector of effective resistances for each query pair
   */
  Eigen::VectorXd computeEffectiveResistanceBatched(
    const std::vector<std::pair<size_t, size_t>>& pairs,
    size_t chunkSize = DEFAULT_CHUNK_SIZE) const;

  /**
   * @brief Solve L_pinned * X = I in multi-column chunks, returning the N x N
   * solution matrix X.
   *
   * @param chunkSize Number of columns to solve per chunk
   * @return Dense N x N solution matrix X
   */
  Eigen::MatrixXd solveIdentityChunked(
    size_t chunkSize = DEFAULT_CHUNK_SIZE) const;

  /**
   * @brief Compute all-pairs effective resistance matrix R of size N x N.
   *
   * Solves L X = I with pinned reference nodes, giving all pairwise resistances
   * R_ij = X_ii + X_jj - 2 * X_ij.
   *
   * @param chunkSize Number of columns per solve chunk
   * @return Symmetric N x N matrix of effective resistances
   */
  Eigen::MatrixXd computeAllPairsEffectiveResistance(
    size_t chunkSize = DEFAULT_CHUNK_SIZE) const;

  /**
   * @brief Compute total Kirchhoff index K(G) = sum_{i < j} R_ij.
   *
   * For connected graphs, K(G) = N * Tr(L^+) = N * sum_{k=2}^N (1 / lambda_k).
   * Returns infinity if the graph is disconnected.
   *
   * @param chunkSize Validated (> 0) for backward compatibility, but unused
   *                  by the contraction/Takahashi implementation.
   */
  double computeKirchhoffIndex(size_t chunkSize = DEFAULT_CHUNK_SIZE) const;

  /**
   * @brief Compute Kirchhoff index from Laplacian non-zero eigenvalues for
   * verification.
   */
  double computeKirchhoffIndexSpectral() const;

  /**
   * @brief Compute Moore-Penrose pseudo-inverse of the Laplacian L^+ (size N x
   * N).
   *
   * Satisfies L L^+ L = L and L^+ 1 = 0.
   *
   * @param chunkSize Number of columns per solve chunk
   */
  Eigen::MatrixXd computeMoorePenrosePseudoInverse(
    size_t chunkSize = DEFAULT_CHUNK_SIZE) const;

  /**
   * @brief Compute random-walk commute time between node i and node j:
   *        C_ij = 2 * M * R_ij, where 2 * M = Tr(L) is the total graph volume.
   */
  double computeCommuteTime(size_t i, size_t j) const;

  /**
   * @brief Compute all-pairs commute time matrix: C = 2 * M * R.
   *
   * @param chunkSize Number of columns per solve chunk
   */
  Eigen::MatrixXd computeAllPairsCommuteTime(
    size_t chunkSize = DEFAULT_CHUNK_SIZE) const;

  /**
   * @brief Compute total effective resistance from each node to all other
   * nodes: S_i = sum_{j} R_ij.
   *
   * @param chunkSize Validated (> 0) for backward compatibility, but unused
   *                  by the contraction/Takahashi implementation.
   */
  Eigen::VectorXd computeTotalResistancePerNode(
    size_t chunkSize = DEFAULT_CHUNK_SIZE) const;

  /**
   * @brief Compute resistance centrality for each node: (N - 1) / sum_{j != i}
   * R_ij. Higher values indicate nodes closer to all other nodes in resistance
   * distance.
   *
   * @param chunkSize Validated (> 0) for backward compatibility, but unused
   *                  by the contraction/Takahashi implementation.
   */
  Eigen::VectorXd computeResistanceCentrality(
    size_t chunkSize = DEFAULT_CHUNK_SIZE) const;

private:
  size_t numNodes_{ 0 };
  size_t numEdges_{ 0 };
  double totalWeight_{ 0.0 };
  Eigen::SparseMatrix<double> L_{};
  Eigen::SparseMatrix<double> L_pinned_{};

  std::vector<std::vector<size_t>> connectedComponents_{};
  std::vector<size_t> nodeComponentId_{};
  std::vector<size_t> referenceNodePerComponent_{};
  std::vector<double> componentTotalWeight_{};

  /// guards lazy factorization in ensureFactorized() /
  /// ensureReducedFactorized() while keeping ResistanceDistanceAnalysis
  /// copyable
  std::shared_ptr<std::mutex> factorizationMutex_{
    std::make_shared<std::mutex>()
  };

  /// factorization of L_pinned_; replaced (never mutated) on refactorization,
  /// so that copies of this object may share it
  mutable std::shared_ptr<const pylimer_tools::utils::SparseLDLTSolver>
    solver_{};
  mutable bool solverFactorized_{ false };

  /// immutable degree-1 tree peeling and degree-2 chain contraction metadata;
  /// shared safely across copies
  struct ContractedGraphData;
  std::shared_ptr<const ContractedGraphData> contracted_{};

  /// factorization of L_reduced_pinned; replaced (never mutated) on
  /// refactorization, so that copies of this object may share it
  mutable std::shared_ptr<const pylimer_tools::utils::SparseLDLTSolver>
    reducedSolver_{};
  mutable bool reducedSolverFactorized_{ false };

  void initializeFromEdges(const std::vector<size_t>& springFrom,
                           const std::vector<size_t>& springTo,
                           const std::vector<double>& weights,
                           size_t numNodes);
  void findComponentsAndSetupPinnedSystem();
  void ensureFactorized() const;
  void ensureReducedFactorized() const;
};

} // namespace pylimer_tools::topo

#endif // RESISTANCE_DISTANCE_ANALYSIS_H
