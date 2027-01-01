#include "ResistanceDistanceAnalysis.h"

#include "../entities/Universe.h"
#include "../utils/GraphLaplacianUtils.h"
#include "../utils/ParallelExceptionGuard.h"
#include "../utils/utilityMacros.h"
#include "DegreeTwoContraction.h"
#include <Eigen/Eigenvalues>
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::topo {

struct ContractedChainData
{
  size_t jA{ 0 };
  size_t jB{ 0 };
  bool isSelfLoop{ false };
  double totalResistance{ 0.0 };
  std::vector<size_t> interiorNodes{};
  std::vector<double> cumRes{};
  std::vector<double> fracT{};
  std::vector<double> localGreenDiag{};
};

struct ReducedRhsTerm
{
  size_t junction{ 0 };
  double coeff{ 0.0 };
};

struct ReducedPairSetup
{
  double baseResistance{ 0.0 };
  std::array<ReducedRhsTerm, 4> terms{};
  size_t numTerms{ 0 };
};

namespace {

  struct RawEdge
  {
    size_t u{ 0 };
    size_t v{ 0 };
    double resistance{ 0.0 };
  };

  void addReducedRhsTerm(std::array<ReducedRhsTerm, 4>& terms,
                         size_t& numTerms,
                         const size_t compRefJ,
                         const size_t junction,
                         const double coeff)
  {
    if (junction == compRefJ) {
      return;
    }
    for (size_t idx = 0; idx < numTerms; ++idx) {
      if (terms[idx].junction == junction) {
        terms[idx].coeff += coeff;
        return;
      }
    }
    terms[numTerms++] = ReducedRhsTerm{ junction, coeff };
  }

} // namespace

struct ResistanceDistanceAnalysis::ContractedGraphData
{
  size_t numJunctions{ 0 };
  std::vector<uint8_t> isPeeled{};
  std::vector<size_t> peelOrder{};
  std::vector<size_t> peelParent{};
  std::vector<double> peelEdgeRes{};
  std::vector<double> subtreeMass{};
  std::vector<size_t> coreRoot{};
  std::vector<size_t> peelDepth{};
  std::vector<double> distToCore{};

  std::vector<size_t> reducedJunctionNodes{};
  std::vector<size_t> nodeToReducedJunction{};
  std::vector<size_t> nodeChainId{};
  std::vector<size_t> nodeChainPos{};
  std::vector<ContractedChainData> chains{};

  Eigen::SparseMatrix<double> L_reduced_pinned{};
  std::vector<size_t> refJunctionPerComp{};

  void addCoreNodeTerms(std::array<ReducedRhsTerm, 4>& terms,
                        size_t& numTerms,
                        const size_t compRefJ,
                        const size_t coreNode,
                        const double sign) const
  {
    const size_t jIdx = nodeToReducedJunction[coreNode];
    if (jIdx != kNotJunction) {
      addReducedRhsTerm(terms, numTerms, compRefJ, jIdx, sign);
      return;
    }
    const ContractedChainData& cd = chains[nodeChainId[coreNode]];
    if (cd.isSelfLoop) {
      addReducedRhsTerm(terms, numTerms, compRefJ, cd.jA, sign);
      return;
    }
    const double t = cd.fracT[nodeChainPos[coreNode]];
    addReducedRhsTerm(terms, numTerms, compRefJ, cd.jA, sign * (1.0 - t));
    addReducedRhsTerm(terms, numTerms, compRefJ, cd.jB, sign * t);
  }

  ReducedPairSetup prepareReducedPair(const size_t compRefJ,
                                      const size_t i,
                                      const size_t j) const
  {
    ReducedPairSetup setup;
    const size_t ci = coreRoot[i];
    const size_t cj = coreRoot[j];

    if (ci == cj) {
      size_t a = i;
      size_t b = j;
      double pathRes = 0.0;
      while (peelDepth[a] > peelDepth[b]) {
        pathRes += peelEdgeRes[a];
        a = peelParent[a];
      }
      while (peelDepth[b] > peelDepth[a]) {
        pathRes += peelEdgeRes[b];
        b = peelParent[b];
      }
      while (a != b) {
        pathRes += peelEdgeRes[a] + peelEdgeRes[b];
        a = peelParent[a];
        b = peelParent[b];
      }
      setup.baseResistance = pathRes;
      return setup;
    }

    const double treePart = distToCore[i] + distToCore[j];
    const size_t ji = nodeToReducedJunction[ci];
    const size_t jj = nodeToReducedJunction[cj];

    double gLocal = 0.0;
    if (ji == kNotJunction) {
      gLocal += chains[nodeChainId[ci]].localGreenDiag[nodeChainPos[ci]];
    }
    if (jj == kNotJunction) {
      gLocal += chains[nodeChainId[cj]].localGreenDiag[nodeChainPos[cj]];
    }
    if (ji == kNotJunction && jj == kNotJunction &&
        nodeChainId[ci] == nodeChainId[cj]) {
      const ContractedChainData& cd = chains[nodeChainId[ci]];
      const double si = cd.cumRes[nodeChainPos[ci]];
      const double sj = cd.cumRes[nodeChainPos[cj]];
      const double sMin = std::min(si, sj);
      const double sMax = std::max(si, sj);
      gLocal -=
        2.0 * (sMin * ((cd.totalResistance - sMax) / cd.totalResistance));
    }

    setup.baseResistance = treePart + gLocal;

    size_t rawCount = 0;
    addCoreNodeTerms(setup.terms, rawCount, compRefJ, ci, 1.0);
    addCoreNodeTerms(setup.terms, rawCount, compRefJ, cj, -1.0);

    size_t outCount = 0;
    for (size_t idx = 0; idx < rawCount; ++idx) {
      if (setup.terms[idx].coeff != 0.0) {
        setup.terms[outCount++] = setup.terms[idx];
      }
    }
    setup.numTerms = outCount;
    return setup;
  }
};

ResistanceDistanceAnalysis::ResistanceDistanceAnalysis(
  const std::vector<size_t>& springFrom,
  const std::vector<size_t>& springTo,
  const std::vector<double>& weights,
  const size_t numNodes)
{
  initializeFromEdges(springFrom, springTo, weights, numNodes);
}

ResistanceDistanceAnalysis::ResistanceDistanceAnalysis(
  const Eigen::SparseMatrix<double>& L)
{
  pylimer_tools::utils::validateGraphLaplacian(L);

  // Validation tolerates roundoff in the symmetry and in the signs, hence
  // rebuild the Laplacian from its edges
  const Eigen::SparseMatrix<double> transposed = L.transpose();
  const Eigen::SparseMatrix<double> symmetric = 0.5 * (L + transposed);
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  std::vector<double> weights;
  for (int k = 0; k < symmetric.outerSize(); ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(symmetric, k); it;
         ++it) {
      if (it.row() < it.col() && it.value() < 0.0) {
        springFrom.push_back(static_cast<size_t>(it.row()));
        springTo.push_back(static_cast<size_t>(it.col()));
        weights.push_back(-it.value());
      }
    }
  }
  initializeFromEdges(
    springFrom, springTo, weights, static_cast<size_t>(L.rows()));
}

ResistanceDistanceAnalysis::ResistanceDistanceAnalysis(
  const pylimer_tools::entities::Universe& universe)
{
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  size_t nNodes = 0;
  pylimer_tools::utils::extractUniverseEdges(
    universe, springFrom, springTo, nNodes);
  initializeFromEdges(springFrom, springTo, {}, nNodes);
}

ResistanceDistanceAnalysis
ResistanceDistanceAnalysis::fromMatrix(const Eigen::SparseMatrix<double>& L)
{
  return ResistanceDistanceAnalysis(L);
}

ResistanceDistanceAnalysis
ResistanceDistanceAnalysis::fromUniverse(
  const pylimer_tools::entities::Universe& universe)
{
  return ResistanceDistanceAnalysis(universe);
}

void
ResistanceDistanceAnalysis::initializeFromEdges(
  const std::vector<size_t>& springFrom,
  const std::vector<size_t>& springTo,
  const std::vector<double>& weights,
  const size_t numNodes)
{
  L_ = pylimer_tools::utils::assembleGraphLaplacian(springFrom,
                                                    springTo,
                                                    weights,
                                                    numNodes,
                                                    &numNodes_,
                                                    &numEdges_,
                                                    &totalWeight_);
  findComponentsAndSetupPinnedSystem();
}

void
ResistanceDistanceAnalysis::findComponentsAndSetupPinnedSystem()
{
  pylimer_tools::utils::computeConnectedComponents(
    L_, connectedComponents_, &nodeComponentId_, &componentTotalWeight_);

  referenceNodePerComponent_.clear();
  referenceNodePerComponent_.reserve(connectedComponents_.size());
  for (const std::vector<size_t>& comp : connectedComponents_) {
    referenceNodePerComponent_.push_back(comp[0]);
  }

  std::vector<bool> isRefNode(numNodes_, false);
  for (const size_t r : referenceNodePerComponent_) {
    isRefNode[r] = true;
  }

  std::vector<Eigen::Triplet<double>> pinnedTriplets;
  pinnedTriplets.reserve(static_cast<size_t>(L_.nonZeros()) +
                         referenceNodePerComponent_.size());

  for (int k = 0; k < L_.outerSize(); ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(L_, k); it; ++it) {
      const size_t r = static_cast<size_t>(it.row());
      const size_t c = static_cast<size_t>(it.col());
      if (isRefNode[r] || isRefNode[c]) {
        // Zero out off-diagonals on reference rows and columns
        if (r == c && isRefNode[r]) {
          // Reference node diagonal will be set to 1.0 below
          continue;
        }
      } else {
        pinnedTriplets.emplace_back(
          static_cast<int>(r), static_cast<int>(c), it.value());
      }
    }
  }

  // Ensure reference nodes always have diagonal 1.0 even if isolated
  for (const size_t r : referenceNodePerComponent_) {
    pinnedTriplets.emplace_back(static_cast<int>(r), static_cast<int>(r), 1.0);
  }

  L_pinned_.resize(static_cast<Eigen::Index>(numNodes_),
                   static_cast<Eigen::Index>(numNodes_));
  L_pinned_.setFromTriplets(pinnedTriplets.begin(), pinnedTriplets.end());
  L_pinned_.makeCompressed();

  solverFactorized_ = false;
  reducedSolver_.reset();
  reducedSolverFactorized_ = false;

  if (numNodes_ == 0) {
    contracted_.reset();
    return;
  }

  // Extract undirected edges (u < v) with positive conductance w = -L_(u, v)
  std::vector<RawEdge> rawEdges;
  rawEdges.reserve(numEdges_);
  for (int k = 0; k < L_.outerSize(); ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(L_, k); it; ++it) {
      const size_t r = static_cast<size_t>(it.row());
      const size_t c = static_cast<size_t>(it.col());
      const double val = it.value();
      if (r < c && val < 0.0) {
        const double w = -val;
        rawEdges.push_back(RawEdge{ r, c, 1.0 / w });
      }
    }
  }

  std::shared_ptr<ContractedGraphData> data =
    std::make_shared<ContractedGraphData>();
  const size_t nEdgesRaw = rawEdges.size();

  // Build flat CSR adjacency for O(N + E) degree-1 tree peeling
  std::vector<size_t> adjOffsets(numNodes_ + 1, 0);
  for (size_t e = 0; e < nEdgesRaw; ++e) {
    adjOffsets[rawEdges[e].u + 1] += 1;
    adjOffsets[rawEdges[e].v + 1] += 1;
  }
  std::partial_sum(adjOffsets.begin(), adjOffsets.end(), adjOffsets.begin());
  std::vector<size_t> adjEdge(adjOffsets[numNodes_], 0);
  std::vector<size_t> adjCursor(adjOffsets.begin(),
                                adjOffsets.begin() +
                                  static_cast<std::ptrdiff_t>(numNodes_));
  for (size_t e = 0; e < nEdgesRaw; ++e) {
    adjEdge[adjCursor[rawEdges[e].u]++] = e;
    adjEdge[adjCursor[rawEdges[e].v]++] = e;
  }

  // Phase A: Degree-1 tree peeling
  std::vector<size_t> activeDeg(numNodes_, 0);
  for (size_t u = 0; u < numNodes_; ++u) {
    activeDeg[u] = adjOffsets[u + 1] - adjOffsets[u];
  }

  std::vector<uint8_t> edgePeeled(nEdgesRaw, 0);
  data->isPeeled.assign(numNodes_, 0);
  data->peelOrder.reserve(numNodes_);
  data->peelParent.assign(numNodes_, 0);
  data->peelEdgeRes.assign(numNodes_, 0.0);

  std::vector<size_t> peelQueue;
  peelQueue.reserve(numNodes_);
  for (size_t u = 0; u < numNodes_; ++u) {
    if (activeDeg[u] == 1) {
      peelQueue.push_back(u);
    }
  }

  size_t qHead = 0;
  while (qHead < peelQueue.size()) {
    const size_t u = peelQueue[qHead++];
    // Never peel a vertex whose active degree has already dropped to 0
    if (activeDeg[u] != 1) {
      continue;
    }

    size_t remEdge = nEdgesRaw;
    for (size_t idx = adjOffsets[u]; idx < adjOffsets[u + 1]; ++idx) {
      const size_t e = adjEdge[idx];
      if (edgePeeled[e] == 0) {
        remEdge = e;
        break;
      }
    }
    RUNTIME_EXP_IFN(remEdge < nEdgesRaw,
                    "Degree-1 peeling invariant violated: no active edge");

    const size_t p =
      (rawEdges[remEdge].u == u) ? rawEdges[remEdge].v : rawEdges[remEdge].u;
    data->isPeeled[u] = 1;
    edgePeeled[remEdge] = 1;
    data->peelOrder.push_back(u);
    data->peelParent[u] = p;
    data->peelEdgeRes[u] = rawEdges[remEdge].resistance;

    activeDeg[u] -= 1;
    activeDeg[p] -= 1;
    if (activeDeg[p] == 1) {
      peelQueue.push_back(p);
    }
  }

  // Accumulate subtree masses bottom-up (leaves first)
  data->subtreeMass.assign(numNodes_, 1.0);
  for (const size_t u : data->peelOrder) {
    data->subtreeMass[data->peelParent[u]] += data->subtreeMass[u];
  }

  // Propagate core roots, depths, and resistances top-down (closest to core
  // first)
  data->coreRoot.resize(numNodes_);
  std::iota(data->coreRoot.begin(), data->coreRoot.end(), 0);
  data->peelDepth.assign(numNodes_, 0);
  data->distToCore.assign(numNodes_, 0.0);
  for (size_t idx = data->peelOrder.size(); idx > 0; --idx) {
    const size_t u = data->peelOrder[idx - 1];
    const size_t p = data->peelParent[u];
    data->coreRoot[u] = data->coreRoot[p];
    data->peelDepth[u] = data->peelDepth[p] + 1;
    data->distToCore[u] = data->distToCore[p] + data->peelEdgeRes[u];
  }

  // Phase B: Degree-2 chain contraction on the remaining unpeeled core
  DegreeTwoContractionResult contraction = contractDegreeTwoPaths(
    numNodes_,
    nEdgesRaw,
    [&rawEdges,
     &edgePeeled](const size_t e) -> std::pair<std::int64_t, std::int64_t> {
      if (edgePeeled[e] != 0) {
        return { -1, -1 };
      }
      return { static_cast<std::int64_t>(rawEdges[e].u),
               static_cast<std::int64_t>(rawEdges[e].v) };
    });

  data->nodeToReducedJunction.assign(numNodes_, kNotJunction);
  data->reducedJunctionNodes.reserve(contraction.junctionVertices.size());
  for (const size_t v : contraction.junctionVertices) {
    if (data->isPeeled[v] == 0) {
      data->nodeToReducedJunction[v] = data->reducedJunctionNodes.size();
      data->reducedJunctionNodes.push_back(v);
    }
  }
  data->numJunctions = data->reducedJunctionNodes.size();

  data->nodeChainId.assign(numNodes_, kNotJunction);
  data->nodeChainPos.assign(numNodes_, 0);
  data->chains.reserve(contraction.chains.size());
  for (size_t cIdx = 0; cIdx < contraction.chains.size(); ++cIdx) {
    ContractedChain& c = contraction.chains[cIdx];
    const size_t jA = data->nodeToReducedJunction[c.start];
    const size_t jB = data->nodeToReducedJunction[c.end];
    RUNTIME_EXP_IFN(jA != kNotJunction && jB != kNotJunction,
                    "Contracted chain endpoint is not an unpeeled junction");

    ContractedChainData cd;
    cd.jA = jA;
    cd.jB = jB;
    cd.isSelfLoop = (jA == jB);

    const size_t k = c.interiorVertices.size();
    cd.cumRes.resize(k);
    cd.fracT.resize(k);
    cd.localGreenDiag.resize(k);

    double running = 0.0;
    for (size_t m = 0; m < k; ++m) {
      running += rawEdges[c.edges[m]].resistance;
      cd.cumRes[m] = running;
      const size_t v = c.interiorVertices[m];
      data->nodeChainId[v] = cIdx;
      data->nodeChainPos[v] = m;
    }
    running += rawEdges[c.edges[k]].resistance;
    cd.totalResistance = running;

    for (size_t m = 0; m < k; ++m) {
      const double s = cd.cumRes[m];
      const double t = s / running;
      cd.fracT[m] = t;
      cd.localGreenDiag[m] = s * (1.0 - t);
    }

    cd.interiorNodes = std::move(c.interiorVertices);
    data->chains.push_back(std::move(cd));
  }

  // Pin one reference junction per connected component
  data->refJunctionPerComp.assign(connectedComponents_.size(), kNotJunction);
  for (size_t j = 0; j < data->numJunctions; ++j) {
    const size_t comp = nodeComponentId_[data->reducedJunctionNodes[j]];
    if (data->refJunctionPerComp[comp] == kNotJunction) {
      data->refJunctionPerComp[comp] = j;
    }
  }

  std::vector<uint8_t> isRefJ(data->numJunctions, 0);
  for (const size_t rj : data->refJunctionPerComp) {
    RUNTIME_EXP_IFN(rj != kNotJunction,
                    "Connected component has no unpeeled junction vertex");
    isRefJ[rj] = 1;
  }

  std::vector<Eigen::Triplet<double>> redTriplets;
  redTriplets.reserve(data->chains.size() * 4 + data->numJunctions);
  for (const ContractedChainData& cd : data->chains) {
    if (cd.isSelfLoop) {
      continue;
    }
    const double wEff = 1.0 / cd.totalResistance;
    const int a = static_cast<int>(cd.jA);
    const int b = static_cast<int>(cd.jB);
    const bool aRef = (isRefJ[cd.jA] != 0);
    const bool bRef = (isRefJ[cd.jB] != 0);
    if (!aRef) {
      redTriplets.emplace_back(a, a, wEff);
    }
    if (!bRef) {
      redTriplets.emplace_back(b, b, wEff);
    }
    if (!aRef && !bRef) {
      redTriplets.emplace_back(a, b, -wEff);
      redTriplets.emplace_back(b, a, -wEff);
    }
  }
  for (const size_t rj : data->refJunctionPerComp) {
    const int r = static_cast<int>(rj);
    redTriplets.emplace_back(r, r, 1.0);
  }

  data->L_reduced_pinned.resize(static_cast<Eigen::Index>(data->numJunctions),
                                static_cast<Eigen::Index>(data->numJunctions));
  data->L_reduced_pinned.setFromTriplets(redTriplets.begin(),
                                         redTriplets.end());
  data->L_reduced_pinned.makeCompressed();

  contracted_ = std::move(data);
}

void
ResistanceDistanceAnalysis::ensureReducedFactorized() const
{
  std::lock_guard<std::mutex> lock(*factorizationMutex_);
  if (!reducedSolverFactorized_) {
    RUNTIME_EXP_IFN(contracted_ != nullptr,
                    "Contracted graph data is not initialized");
    std::shared_ptr<pylimer_tools::utils::SparseLDLTSolver> newSolver =
      std::make_shared<pylimer_tools::utils::SparseLDLTSolver>();
    RUNTIME_EXP_IFN(newSolver->compute(contracted_->L_reduced_pinned),
                    "LDLT factorization of reduced pinned Laplacian failed");
    reducedSolver_ = std::move(newSolver);
    reducedSolverFactorized_ = true;
  }
}

void
ResistanceDistanceAnalysis::ensureFactorized() const
{
  std::lock_guard<std::mutex> lock(*factorizationMutex_);
  if (!solverFactorized_) {
    std::shared_ptr<pylimer_tools::utils::SparseLDLTSolver> newSolver =
      std::make_shared<pylimer_tools::utils::SparseLDLTSolver>();
    RUNTIME_EXP_IFN(newSolver->compute(L_pinned_),
                    "LDLT factorization of pinned Laplacian failed");
    solver_ = std::move(newSolver);
    solverFactorized_ = true;
  }
}

double
ResistanceDistanceAnalysis::computeEffectiveResistance(const size_t i,
                                                       const size_t j) const
{
  INVALIDINDEX_EXP_IFN(i < numNodes_ && j < numNodes_,
                       "Node index out of range");

  if (i == j) {
    return 0.0;
  }

  if (nodeComponentId_[i] != nodeComponentId_[j]) {
    return std::numeric_limits<double>::infinity();
  }

  const size_t comp = nodeComponentId_[i];
  const ContractedGraphData& data = *contracted_;
  const size_t refJ = data.refJunctionPerComp[comp];
  const ReducedPairSetup setup = data.prepareReducedPair(refJ, i, j);

  if (setup.numTerms == 0) {
    return std::max(0.0, setup.baseResistance);
  }

  ensureReducedFactorized();
  Eigen::VectorXd b =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(data.numJunctions));
  for (size_t idx = 0; idx < setup.numTerms; ++idx) {
    b(static_cast<Eigen::Index>(setup.terms[idx].junction)) =
      setup.terms[idx].coeff;
  }

  const Eigen::VectorXd v = reducedSolver_->solve(b);
  double junctionPart = 0.0;
  for (size_t idx = 0; idx < setup.numTerms; ++idx) {
    junctionPart += setup.terms[idx].coeff *
                    v(static_cast<Eigen::Index>(setup.terms[idx].junction));
  }

  return std::max(0.0, setup.baseResistance + junctionPart);
}

Eigen::VectorXd
ResistanceDistanceAnalysis::computeEffectiveResistanceBatched(
  const std::vector<std::pair<size_t, size_t>>& pairs,
  const size_t chunkSize) const
{
  INVALIDARG_EXP_IFN(chunkSize > 0, "chunkSize must be > 0");
  const size_t B = pairs.size();
  Eigen::VectorXd result = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(B));
  if (B == 0) {
    return result;
  }

  const ContractedGraphData& data = *contracted_;
  std::vector<size_t> activePairIndices;
  std::vector<ReducedPairSetup> activeSetups;
  activePairIndices.reserve(B);
  activeSetups.reserve(B);

  for (size_t b = 0; b < B; ++b) {
    const size_t i = pairs[b].first;
    const size_t j = pairs[b].second;
    INVALIDINDEX_EXP_IFN(i < numNodes_ && j < numNodes_,
                         "Node index out of range in batched resistance pairs");

    if (i == j) {
      result(static_cast<Eigen::Index>(b)) = 0.0;
    } else if (nodeComponentId_[i] != nodeComponentId_[j]) {
      result(static_cast<Eigen::Index>(b)) =
        std::numeric_limits<double>::infinity();
    } else {
      const size_t refJ = data.refJunctionPerComp[nodeComponentId_[i]];
      const ReducedPairSetup setup = data.prepareReducedPair(refJ, i, j);
      if (setup.numTerms == 0) {
        result(static_cast<Eigen::Index>(b)) =
          std::max(0.0, setup.baseResistance);
      } else {
        activePairIndices.push_back(b);
        activeSetups.push_back(setup);
      }
    }
  }

  if (activePairIndices.empty()) {
    return result;
  }

  ensureReducedFactorized();

  const Eigen::Index nJ = static_cast<Eigen::Index>(data.numJunctions);
  const size_t numActive = activePairIndices.size();
  const size_t numChunks = (numActive + chunkSize - 1) / chunkSize;

  utils::ParallelExceptionGuard exceptionGuard;
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(dynamic) if (numChunks > 1)
#endif
  for (size_t chunkIdx = 0; chunkIdx < numChunks; ++chunkIdx) {
    exceptionGuard.run([&]() {
      const size_t start = chunkIdx * chunkSize;
      const size_t curChunk = std::min(chunkSize, numActive - start);
      Eigen::MatrixXd Brhs =
        Eigen::MatrixXd::Zero(nJ, static_cast<Eigen::Index>(curChunk));

      for (size_t c = 0; c < curChunk; ++c) {
        const ReducedPairSetup& setup = activeSetups[start + c];
        const Eigen::Index col = static_cast<Eigen::Index>(c);
        for (size_t idx = 0; idx < setup.numTerms; ++idx) {
          Brhs(static_cast<Eigen::Index>(setup.terms[idx].junction), col) =
            setup.terms[idx].coeff;
        }
      }

      const Eigen::MatrixXd V = reducedSolver_->solve(Brhs);

      for (size_t c = 0; c < curChunk; ++c) {
        const size_t b = activePairIndices[start + c];
        const ReducedPairSetup& setup = activeSetups[start + c];
        const Eigen::Index col = static_cast<Eigen::Index>(c);
        double junctionPart = 0.0;
        for (size_t idx = 0; idx < setup.numTerms; ++idx) {
          junctionPart +=
            setup.terms[idx].coeff *
            V(static_cast<Eigen::Index>(setup.terms[idx].junction), col);
        }
        result(static_cast<Eigen::Index>(b)) =
          std::max(0.0, setup.baseResistance + junctionPart);
      }
    });
  }
  exceptionGuard.rethrowIfException();

  return result;
}

Eigen::MatrixXd
ResistanceDistanceAnalysis::solveIdentityChunked(const size_t chunkSize) const
{
  INVALIDARG_EXP_IFN(chunkSize > 0, "chunkSize must be > 0");
  ensureFactorized();
  if (numNodes_ == 0) {
    return Eigen::MatrixXd(0, 0);
  }

  const Eigen::Index N = static_cast<Eigen::Index>(numNodes_);
  Eigen::MatrixXd X(N, N);
  const Eigen::Index chunkSizeIdx = static_cast<Eigen::Index>(chunkSize);
  const Eigen::Index numChunks = (N + chunkSizeIdx - 1) / chunkSizeIdx;

  // Solve in chunks of columns to bound the size of the dense right-hand sides.
  // Chunks are distributed over threads; the sparse triangular solves
  // themselves do not use dense BLAS, hence, small chunks are the fastest.
  utils::ParallelExceptionGuard exceptionGuard;
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(dynamic) if (N > 256 && numChunks > 1)
#endif
  for (Eigen::Index chunkIdx = 0; chunkIdx < numChunks; ++chunkIdx) {
    exceptionGuard.run([&]() {
      const Eigen::Index colStart = chunkIdx * chunkSizeIdx;
      const Eigen::Index curChunk = std::min(chunkSizeIdx, N - colStart);
      Eigen::MatrixXd I_chunk = Eigen::MatrixXd::Zero(N, curChunk);
      I_chunk.middleRows(colStart, curChunk).setIdentity();
      X.middleCols(colStart, curChunk).noalias() = solver_->solve(I_chunk);
    });
  }
  exceptionGuard.rethrowIfException();

  return X;
}

Eigen::MatrixXd
ResistanceDistanceAnalysis::computeAllPairsEffectiveResistance(
  const size_t chunkSize) const
{
  Eigen::MatrixXd X = solveIdentityChunked(chunkSize);

  // Zero out rows and columns corresponding to pinned reference nodes
  for (const size_t r : referenceNodePerComponent_) {
    X.row(static_cast<Eigen::Index>(r)).setZero();
    X.col(static_cast<Eigen::Index>(r)).setZero();
  }

  const Eigen::VectorXd diagX = X.diagonal();
  const Eigen::Index N = static_cast<Eigen::Index>(numNodes_);
  if (connectedComponents_.size() == 1) {
    Eigen::MatrixXd R = -2.0 * X;
    R.colwise() += diagX;
    R.rowwise() += diagX.transpose();
    R = R.cwiseMax(0.0);
    R.diagonal().setZero();
    return R;
  }

  Eigen::MatrixXd R(N, N);
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (N > 128)
#endif
  for (Eigen::Index j = 0; j < N; ++j) {
    const size_t compJ = nodeComponentId_[static_cast<size_t>(j)];
    const double diagJ = diagX(j);
    for (Eigen::Index i = 0; i < N; ++i) {
      if (i == j) {
        R(i, j) = 0.0;
      } else if (compJ != nodeComponentId_[static_cast<size_t>(i)]) {
        R(i, j) = std::numeric_limits<double>::infinity();
      } else {
        const double res = diagX(i) + diagJ - 2.0 * X(i, j);
        R(i, j) = std::max(0.0, res);
      }
    }
  }

  return R;
}

double
ResistanceDistanceAnalysis::computeKirchhoffIndex(const size_t chunkSize) const
{
  if (!isConnected()) {
    return std::numeric_limits<double>::infinity();
  }
  if (numNodes_ <= 1) {
    return 0.0;
  }

  return 0.5 * computeTotalResistancePerNode(chunkSize).sum();
}

double
ResistanceDistanceAnalysis::computeKirchhoffIndexSpectral() const
{
  if (!isConnected()) {
    return std::numeric_limits<double>::infinity();
  }
  if (numNodes_ <= 1) {
    return 0.0;
  }

  const Eigen::MatrixXd denseL = Eigen::MatrixXd(L_);
  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(
    denseL, Eigen::EigenvaluesOnly);
  RUNTIME_EXP_IFN(es.info() == Eigen::Success,
                  "Spectral decomposition of L failed");

  // sorted ascendingly, hence, the first one is the zero mode
  const Eigen::VectorXd nonTrivial =
    es.eigenvalues().tail(es.eigenvalues().size() - 1);
  RUNTIME_EXP_IFN(
    (nonTrivial.array() > 0.0).all(),
    "Connected graph Laplacian has non-positive non-trivial eigenvalue");

  return static_cast<double>(numNodes_) * nonTrivial.cwiseInverse().sum();
}

Eigen::MatrixXd
ResistanceDistanceAnalysis::computeMoorePenrosePseudoInverse(
  const size_t chunkSize) const
{
  Eigen::MatrixXd X = solveIdentityChunked(chunkSize);

  for (const size_t r : referenceNodePerComponent_) {
    X.row(static_cast<Eigen::Index>(r)).setZero();
    X.col(static_cast<Eigen::Index>(r)).setZero();
  }

  if (connectedComponents_.size() == 1) {
    if (numNodes_ <= 1) {
      return Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(numNodes_),
                                   static_cast<Eigen::Index>(numNodes_));
    }
    // P * X * P equals double-centering rows and columns in O(N^2) time
    const Eigen::VectorXd rowMeans = X.rowwise().mean();
    const Eigen::RowVectorXd colMeans = X.colwise().mean();
    const double grandMean = rowMeans.mean();
    X.colwise() -= rowMeans;
    X.rowwise() -= colMeans;
    X.array() += grandMean;
    return X;
  }

  Eigen::MatrixXd Lplus = Eigen::MatrixXd::Zero(
    static_cast<Eigen::Index>(numNodes_), static_cast<Eigen::Index>(numNodes_));

  for (const std::vector<size_t>& comp : connectedComponents_) {
    const size_t nComp = comp.size();
    if (nComp <= 1) {
      continue;
    }

    const Eigen::Index nCompIdx = static_cast<Eigen::Index>(nComp);
    Eigen::VectorXd rowMeans = Eigen::VectorXd::Zero(nCompIdx);
    Eigen::VectorXd colMeans = Eigen::VectorXd::Zero(nCompIdx);

    for (size_t b = 0; b < nComp; ++b) {
      const Eigen::Index colIdx = static_cast<Eigen::Index>(comp[b]);
      double colSum = 0.0;
      for (size_t a = 0; a < nComp; ++a) {
        const double val = X(static_cast<Eigen::Index>(comp[a]), colIdx);
        rowMeans(static_cast<Eigen::Index>(a)) += val;
        colSum += val;
      }
      colMeans(static_cast<Eigen::Index>(b)) =
        colSum / static_cast<double>(nComp);
    }
    rowMeans /= static_cast<double>(nComp);
    const double grandMean = rowMeans.mean();

    for (size_t b = 0; b < nComp; ++b) {
      const Eigen::Index colIdx = static_cast<Eigen::Index>(comp[b]);
      const double cMean = colMeans(static_cast<Eigen::Index>(b));
      for (size_t a = 0; a < nComp; ++a) {
        const Eigen::Index rowIdx = static_cast<Eigen::Index>(comp[a]);
        Lplus(rowIdx, colIdx) = X(rowIdx, colIdx) -
                                rowMeans(static_cast<Eigen::Index>(a)) - cMean +
                                grandMean;
      }
    }
  }

  return Lplus;
}

double
ResistanceDistanceAnalysis::computeCommuteTime(const size_t i,
                                               const size_t j) const
{
  const double R = computeEffectiveResistance(i, j);
  if (std::isinf(R)) {
    return std::numeric_limits<double>::infinity();
  }
  return 2.0 * componentTotalWeight_[nodeComponentId_[i]] * R;
}

Eigen::MatrixXd
ResistanceDistanceAnalysis::computeAllPairsCommuteTime(
  const size_t chunkSize) const
{
  Eigen::MatrixXd C = computeAllPairsEffectiveResistance(chunkSize);
  const Eigen::Index N = C.rows();
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (N > 128)
#endif
  for (Eigen::Index j = 0; j < N; ++j) {
    const double twoM =
      2.0 * componentTotalWeight_[nodeComponentId_[static_cast<size_t>(j)]];
    for (Eigen::Index i = 0; i < N; ++i) {
      const double r = C(i, j);
      C(i, j) =
        std::isinf(r) ? std::numeric_limits<double>::infinity() : twoM * r;
    }
  }
  return C;
}

Eigen::VectorXd
ResistanceDistanceAnalysis::computeTotalResistancePerNode(
  const size_t chunkSize) const
{
  INVALIDARG_EXP_IFN(chunkSize > 0, "chunkSize must be > 0");
  if (numNodes_ <= 1) {
    return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numNodes_));
  }
  if (!isConnected()) {
    return Eigen::VectorXd::Constant(static_cast<Eigen::Index>(numNodes_),
                                     std::numeric_limits<double>::infinity());
  }

  const ContractedGraphData& data = *contracted_;
  const size_t nJ = data.numJunctions;
  const size_t refJ = data.refJunctionPerComp[0];
  const Eigen::Index nJIdx = static_cast<Eigen::Index>(nJ);

  // Assemble reduced right-hand side bJ carrying subtree masses interpolated
  // onto reduced junctions
  Eigen::VectorXd bJ = Eigen::VectorXd::Zero(nJIdx);
  for (size_t j = 0; j < nJ; ++j) {
    bJ(static_cast<Eigen::Index>(j)) =
      data.subtreeMass[data.reducedJunctionNodes[j]];
  }
  for (const ContractedChainData& cd : data.chains) {
    if (cd.isSelfLoop) {
      const Eigen::Index aIdx = static_cast<Eigen::Index>(cd.jA);
      for (const size_t v : cd.interiorNodes) {
        bJ(aIdx) += data.subtreeMass[v];
      }
    } else {
      const Eigen::Index aIdx = static_cast<Eigen::Index>(cd.jA);
      const Eigen::Index bIdx = static_cast<Eigen::Index>(cd.jB);
      for (size_t m = 0; m < cd.interiorNodes.size(); ++m) {
        const double mass = data.subtreeMass[cd.interiorNodes[m]];
        const double t = cd.fracT[m];
        bJ(aIdx) += mass * (1.0 - t);
        bJ(bIdx) += mass * t;
      }
    }
  }
  bJ(static_cast<Eigen::Index>(refJ)) = 0.0;

  Eigen::VectorXd diagXJ = Eigen::VectorXd::Zero(nJIdx);
  Eigen::VectorXd yJ = Eigen::VectorXd::Zero(nJIdx);
  std::vector<double> chainRJ(data.chains.size(), 0.0);

  if (nJ >= 2) {
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> ldlt;
    ldlt.compute(data.L_reduced_pinned);
    RUNTIME_EXP_IFN(
      ldlt.info() == Eigen::Success,
      "SimplicialLDLT factorization of reduced pinned Laplacian failed");

    yJ = ldlt.solve(bJ);
    RUNTIME_EXP_IFN(ldlt.info() == Eigen::Success,
                    "SimplicialLDLT solve on reduced pinned Laplacian failed");
    yJ(static_cast<Eigen::Index>(refJ)) = 0.0;

    // Extract unit lower factor L, diagonal D, and fill-reducing permutation P
    // satisfying P * A * P^T = L * D * L^T, so (A^{-1})_{u, v} = Z_{P(u), P(v)}
    Eigen::SparseMatrix<double> Lmat = ldlt.matrixL();
    Lmat.makeCompressed();
    const Eigen::VectorXd Dvec = ldlt.vectorD();
    const Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int>& perm =
      ldlt.permutationP();
    const Eigen::VectorXi& permIndices = perm.indices();
    const bool hasPerm = (permIndices.size() == nJIdx);

    // Build strictly-lower CSC storage (row > col) with sorted row indices
    std::vector<size_t> colPtr(nJ + 1, 0);
    std::vector<size_t> rowIdx;
    std::vector<double> lVals;
    const size_t approxNnz = static_cast<size_t>(Lmat.nonZeros());
    rowIdx.reserve(approxNnz);
    lVals.reserve(approxNnz);

    std::vector<size_t> sortOrder;
    std::vector<size_t> tmpRows;
    std::vector<double> tmpVals;
    size_t maxColLen = 0;

    for (size_t j = 0; j < nJ; ++j) {
      colPtr[j] = rowIdx.size();
      for (Eigen::SparseMatrix<double>::InnerIterator it(Lmat,
                                                         static_cast<int>(j));
           it;
           ++it) {
        const size_t r = static_cast<size_t>(it.row());
        if (r > j) {
          rowIdx.push_back(r);
          lVals.push_back(it.value());
        }
      }
      const size_t start = colPtr[j];
      const size_t end = rowIdx.size();
      const size_t cnt = end - start;
      if (cnt > maxColLen) {
        maxColLen = cnt;
      }

      bool sorted = true;
      for (size_t p = start + 1; p < end; ++p) {
        if (rowIdx[p] < rowIdx[p - 1]) {
          sorted = false;
          break;
        }
      }
      if (!sorted) {
        sortOrder.resize(cnt);
        std::iota(sortOrder.begin(), sortOrder.end(), 0);
        std::sort(sortOrder.begin(),
                  sortOrder.end(),
                  [&rowIdx, start](const size_t a, const size_t b) {
                    return rowIdx[start + a] < rowIdx[start + b];
                  });
        tmpRows.resize(cnt);
        tmpVals.resize(cnt);
        for (size_t idx = 0; idx < cnt; ++idx) {
          tmpRows[idx] = rowIdx[start + sortOrder[idx]];
          tmpVals[idx] = lVals[start + sortOrder[idx]];
        }
        const std::ptrdiff_t sOff = static_cast<std::ptrdiff_t>(start);
        std::copy(tmpRows.begin(), tmpRows.end(), rowIdx.begin() + sOff);
        std::copy(tmpVals.begin(), tmpVals.end(), lVals.begin() + sOff);
      }
    }
    colPtr[nJ] = rowIdx.size();

    // Takahashi selected inversion for Z = (P * L_reduced_pinned * P^T)^{-1}
    std::vector<double> zVals(lVals.size(), 0.0);
    std::vector<double> zDiag(nJ, 0.0);
    std::vector<long int> inCol(nJ, -1);
    std::vector<double> lWork(maxColLen, 0.0);
    std::vector<double> zWork(maxColLen, 0.0);

    for (size_t jRev = nJ; jRev > 0; --jRev) {
      const size_t j = jRev - 1;
      const size_t pBegin = colPtr[j];
      const size_t pEnd = colPtr[j + 1];
      const size_t cnt = pEnd - pBegin;

      const double dVal = Dvec(static_cast<Eigen::Index>(j));
      RUNTIME_EXP_IFN(
        std::isfinite(dVal) && dVal != 0.0,
        "Zero or non-finite pivot encountered during Takahashi inversion");

      if (cnt == 0) {
        zDiag[j] = 1.0 / dVal;
        continue;
      }

      for (size_t idx = 0; idx < cnt; ++idx) {
        const size_t r = rowIdx[pBegin + idx];
        inCol[r] = static_cast<long int>(idx);
        lWork[idx] = lVals[pBegin + idx];
        zWork[idx] = 0.0;
      }

      // Every unordered pair {k, r} in col(j) with k < r is visited once via
      // column k's strictly-lower entries r > k
      const size_t maxRow = rowIdx[pEnd - 1];
      for (size_t idx = 0; idx < cnt; ++idx) {
        const size_t k = rowIdx[pBegin + idx];
        const double lkj = lWork[idx];
        zWork[idx] -= zDiag[k] * lkj;
        if (idx + 1 == cnt) {
          continue;
        }
        const size_t kBegin = colPtr[k];
        const size_t kEnd = colPtr[k + 1];
        for (size_t pk = kBegin; pk < kEnd; ++pk) {
          const size_t r = rowIdx[pk];
          if (r > maxRow) {
            break;
          }
          const long int posR = inCol[r];
          if (posR >= 0) {
            const size_t posRIdx = static_cast<size_t>(posR);
            const double zrk = zVals[pk];
            zWork[posRIdx] -= zrk * lkj;
            zWork[idx] -= zrk * lWork[posRIdx];
          }
        }
      }

      double diag = 1.0 / dVal;
      for (size_t idx = 0; idx < cnt; ++idx) {
        const double zij = zWork[idx];
        zVals[pBegin + idx] = zij;
        diag -= zij * lWork[idx];
        inCol[rowIdx[pBegin + idx]] = -1;
      }
      zDiag[j] = diag;
    }

    for (size_t u = 0; u < nJ; ++u) {
      if (u == refJ) {
        diagXJ(static_cast<Eigen::Index>(u)) = 0.0;
      } else {
        const size_t pu =
          hasPerm
            ? static_cast<size_t>(permIndices(static_cast<Eigen::Index>(u)))
            : u;
        diagXJ(static_cast<Eigen::Index>(u)) = zDiag[pu];
      }
    }

    for (size_t cIdx = 0; cIdx < data.chains.size(); ++cIdx) {
      const ContractedChainData& cd = data.chains[cIdx];
      if (cd.isSelfLoop || cd.interiorNodes.empty()) {
        continue;
      }
      double xab = 0.0;
      if (cd.jA != refJ && cd.jB != refJ) {
        const size_t pa =
          hasPerm
            ? static_cast<size_t>(permIndices(static_cast<Eigen::Index>(cd.jA)))
            : cd.jA;
        const size_t pb =
          hasPerm
            ? static_cast<size_t>(permIndices(static_cast<Eigen::Index>(cd.jB)))
            : cd.jB;
        const size_t col = std::min(pa, pb);
        const size_t row = std::max(pa, pb);
        const std::vector<size_t>::const_iterator begIt =
          rowIdx.cbegin() + static_cast<std::ptrdiff_t>(colPtr[col]);
        const std::vector<size_t>::const_iterator endIt =
          rowIdx.cbegin() + static_cast<std::ptrdiff_t>(colPtr[col + 1]);
        const std::vector<size_t>::const_iterator foundIt =
          std::lower_bound(begIt, endIt, row);
        RUNTIME_EXP_IFN(foundIt != endIt && *foundIt == row,
                        "Chain endpoint pair missing from Takahashi pattern");
        xab = zVals[static_cast<size_t>(foundIt - rowIdx.cbegin())];
      }
      chainRJ[cIdx] =
        std::max(0.0,
                 diagXJ(static_cast<Eigen::Index>(cd.jA)) +
                   diagXJ(static_cast<Eigen::Index>(cd.jB)) - 2.0 * xab);
    }
  }

  // Recover diagX and rowSumsX for all original vertices in O(N)
  const Eigen::Index N = static_cast<Eigen::Index>(numNodes_);
  Eigen::VectorXd diagX = Eigen::VectorXd::Zero(N);
  Eigen::VectorXd rowSumsX = Eigen::VectorXd::Zero(N);

  diagX(data.reducedJunctionNodes) = diagXJ;
  rowSumsX(data.reducedJunctionNodes) = yJ;

  std::vector<double> suffRight;
  for (size_t cIdx = 0; cIdx < data.chains.size(); ++cIdx) {
    const ContractedChainData& cd = data.chains[cIdx];
    const size_t k = cd.interiorNodes.size();
    if (k == 0) {
      continue;
    }

    const double R_c = cd.totalResistance;
    const double R_J_ab = cd.isSelfLoop ? 0.0 : chainRJ[cIdx];
    const double dA = diagXJ(static_cast<Eigen::Index>(cd.jA));
    const double dB = diagXJ(static_cast<Eigen::Index>(cd.jB));
    const double yA = yJ(static_cast<Eigen::Index>(cd.jA));
    const double yB = yJ(static_cast<Eigen::Index>(cd.jB));

    suffRight.resize(k);
    double runningRight = 0.0;
    for (size_t m = k; m > 0; --m) {
      const size_t idx = m - 1;
      suffRight[idx] = runningRight;
      const size_t v = cd.interiorNodes[idx];
      runningRight += data.subtreeMass[v] * (R_c - cd.cumRes[idx]);
    }

    double runningLeft = 0.0;
    for (size_t m = 0; m < k; ++m) {
      const size_t v = cd.interiorNodes[m];
      const double s = cd.cumRes[m];
      const double t = cd.fracT[m];
      const double oneMinusT = 1.0 - t;
      runningLeft += data.subtreeMass[v] * s;
      const double z_m = oneMinusT * runningLeft + t * suffRight[m];

      const Eigen::Index vIdx = static_cast<Eigen::Index>(v);
      diagX(vIdx) = oneMinusT * dA + t * dB + t * oneMinusT * (R_c - R_J_ab);
      rowSumsX(vIdx) = oneMinusT * yA + t * yB + z_m;
    }
  }

  for (size_t idx = data.peelOrder.size(); idx > 0; --idx) {
    const size_t u = data.peelOrder[idx - 1];
    const size_t p = data.peelParent[u];
    const Eigen::Index uIdx = static_cast<Eigen::Index>(u);
    const Eigen::Index pIdx = static_cast<Eigen::Index>(p);
    diagX(uIdx) = diagX(pIdx) + data.peelEdgeRes[u];
    rowSumsX(uIdx) = rowSumsX(pIdx) + data.peelEdgeRes[u] * data.subtreeMass[u];
  }

  const double traceX = diagX.sum();
  return (static_cast<double>(numNodes_) * diagX.array() + traceX -
          2.0 * rowSumsX.array())
    .max(0.0)
    .matrix();
}

Eigen::VectorXd
ResistanceDistanceAnalysis::computeResistanceCentrality(
  const size_t chunkSize) const
{
  const Eigen::VectorXd tot = computeTotalResistancePerNode(chunkSize);
  const Eigen::Index N = tot.size();
  const double nMinusOne = static_cast<double>(N > 1 ? N - 1 : 1);
  const Eigen::ArrayXd totArr = tot.array();
  return (totArr > 0.0 && totArr.isFinite())
    .select(nMinusOne / totArr, 0.0)
    .matrix();
}

ResistanceDistanceAnalysis
ResistanceDistanceAnalysis::createLinearChain(const size_t numNodes)
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  pylimer_tools::utils::buildLinearChainEdges(numNodes, from, to);
  return ResistanceDistanceAnalysis(from, to, {}, numNodes);
}

ResistanceDistanceAnalysis
ResistanceDistanceAnalysis::createRing(const size_t numNodes)
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  pylimer_tools::utils::buildRingEdges(numNodes, from, to);
  return ResistanceDistanceAnalysis(from, to, {}, numNodes);
}

ResistanceDistanceAnalysis
ResistanceDistanceAnalysis::createComplete(const size_t numNodes)
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  pylimer_tools::utils::buildCompleteGraphEdges(numNodes, from, to);
  return ResistanceDistanceAnalysis(from, to, {}, numNodes);
}

ResistanceDistanceAnalysis
ResistanceDistanceAnalysis::createStar(const size_t numArms,
                                       const size_t armLength)
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  size_t numNodes = 0;
  pylimer_tools::utils::buildStarEdges(numArms, armLength, from, to, numNodes);
  return ResistanceDistanceAnalysis(from, to, {}, numNodes);
}

} // namespace pylimer_tools::topo
