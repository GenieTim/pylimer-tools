#ifdef __APPLE__
// Avoid header symbol conflict between Eigen's lapacke.h and Apple Accelerate.h
#undef EIGEN_USE_LAPACKE
#undef EIGEN_USE_BLAS
#endif

#include "./SparseLDLTSolver.h"

#ifdef __APPLE__
#include <Eigen/AccelerateSupport>
#endif
#include <Eigen/OrderingMethods>
#include <Eigen/SparseCholesky>
#include <stdexcept>
#include <vector>

namespace pylimer_tools::utils {

struct SparseLDLTSolver::Impl
{
  Eigen::ComputationInfo info = Eigen::InvalidInput;

  virtual ~Impl() = default;
  virtual void compute(const Eigen::SparseMatrix<double>& A) = 0;
  virtual void solve(const Eigen::Ref<const Eigen::MatrixXd>& B,
                     Eigen::MatrixXd& X) const = 0;
  virtual void solve(const Eigen::Ref<const Eigen::VectorXd>& b,
                     Eigen::VectorXd& x) const = 0;

  void requireComputed() const
  {
    if (this->info != Eigen::Success) {
      throw std::runtime_error(
        "SparseLDLTSolver::compute() must succeed first");
    }
  }

  template<typename Solver>
  struct Backed;
};

template<typename Solver>
struct SparseLDLTSolver::Impl::Backed final : public SparseLDLTSolver::Impl
{
  Solver solver;

  void compute(const Eigen::SparseMatrix<double>& A) override
  {
    this->solver.compute(A);
    this->info = this->solver.info();
  }

  void solve(const Eigen::Ref<const Eigen::MatrixXd>& B,
             Eigen::MatrixXd& X) const override
  {
    // AccelerateSupport requires contiguous column stride equal to rows()
    // when cols() > 1; wrap with zero-copy Map when contiguous, else copy.
    if (B.cols() == 1 || B.outerStride() == B.rows()) {
      const Eigen::Map<const Eigen::MatrixXd> bMap(
        B.data(), B.rows(), B.cols());
      X.noalias() = this->solver.solve(bMap);
    } else {
      const Eigen::MatrixXd bCopy = B;
      X.noalias() = this->solver.solve(bCopy);
    }
  }

  void solve(const Eigen::Ref<const Eigen::VectorXd>& b,
             Eigen::VectorXd& x) const override
  {
    const Eigen::Map<const Eigen::VectorXd> bMap(b.data(), b.size());
    x.noalias() = this->solver.solve(bMap);
  }
};

SparseLDLTSolver::SparseLDLTSolver(const SparseLDLTBackend backend)
{
  using Matrix = Eigen::SparseMatrix<double>;
  using Simplicial = Impl::Backed<Eigen::SimplicialLDLT<Matrix>>;
  switch (backend) {
    case SparseLDLTBackend::PLATFORM_DEFAULT:
#ifdef __APPLE__
      impl_ = std::make_unique<Impl::Backed<Eigen::AccelerateLDLT<Matrix>>>();
#else
      impl_ = std::make_unique<Simplicial>();
#endif
      return;
    case SparseLDLTBackend::SIMPLICIAL_LDLT:
      impl_ = std::make_unique<Simplicial>();
      return;
    case SparseLDLTBackend::ACCELERATE_LLT:
#ifdef __APPLE__
      impl_ = std::make_unique<Impl::Backed<Eigen::AccelerateLLT<Matrix>>>();
      return;
#else
      throw std::invalid_argument(
        "SparseLDLTBackend::ACCELERATE_LLT is only available on Apple "
        "platforms.");
#endif
    default:
      throw std::invalid_argument("Unknown SparseLDLTBackend");
  }
}

SparseLDLTSolver::~SparseLDLTSolver() = default;
SparseLDLTSolver::SparseLDLTSolver(SparseLDLTSolver&& other) noexcept = default;
SparseLDLTSolver&
SparseLDLTSolver::operator=(SparseLDLTSolver&& other) noexcept = default;

bool
SparseLDLTSolver::compute(const Eigen::SparseMatrix<double>& A)
{
  impl_->compute(A);
  return impl_->info == Eigen::Success;
}

Eigen::ComputationInfo
SparseLDLTSolver::info() const
{
  return impl_->info;
}

void
SparseLDLTSolver::solve(const Eigen::Ref<const Eigen::MatrixXd>& B,
                        Eigen::MatrixXd& X) const
{
  impl_->requireComputed();
  impl_->solve(B, X);
}

Eigen::MatrixXd
SparseLDLTSolver::solveMatrix(const Eigen::Ref<const Eigen::MatrixXd>& B) const
{
  Eigen::MatrixXd X;
  this->solve(B, X);
  return X;
}

Eigen::VectorXd
SparseLDLTSolver::solveVector(const Eigen::Ref<const Eigen::VectorXd>& b) const
{
  impl_->requireComputed();
  Eigen::VectorXd x;
  impl_->solve(b, x);
  return x;
}

std::optional<CholeskyCost>
analyzeCholeskyCost(const Eigen::SparseMatrix<double>& A,
                    const size_t maxFactorNonZeros)
{
  if (A.rows() != A.cols()) {
    throw std::invalid_argument("analyzeCholeskyCost: matrix must be square");
  }

  using Permutation =
    Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int>;
  Permutation inversePermutation;
  Eigen::AMDOrdering<int> ordering;
  ordering(A.selfadjointView<Eigen::Lower>(), inversePermutation);
  const Permutation permutation = inversePermutation.inverse();
  Eigen::SparseMatrix<double> upper(A.rows(), A.cols());
  upper.selfadjointView<Eigen::Upper>() =
    A.selfadjointView<Eigen::Lower>().twistedBy(permutation);

  // The non-zeros of row k of the factor are the nodes of the elimination tree
  // on the paths from the non-zeros of row k of the matrix up to k
  const Eigen::Index n = upper.rows();
  std::vector<Eigen::Index> parent(static_cast<size_t>(n), -1);
  std::vector<Eigen::Index> lastRow(static_cast<size_t>(n), -1);
  std::vector<size_t> columnCounts(static_cast<size_t>(n), 1);
  CholeskyCost cost;
  for (Eigen::Index k = 0; k < n; ++k) {
    lastRow[static_cast<size_t>(k)] = k;
    cost.factorNonZeros += 1;
    for (Eigen::SparseMatrix<double>::InnerIterator it(upper, k); it; ++it) {
      size_t node = static_cast<size_t>(it.row());
      while (lastRow[node] != k) {
        if (parent[node] < 0) {
          parent[node] = k;
        }
        lastRow[node] = k;
        columnCounts[node] += 1;
        cost.factorNonZeros += 1;
        node = static_cast<size_t>(parent[node]);
      }
    }
    if (cost.factorNonZeros > maxFactorNonZeros) {
      return std::nullopt;
    }
  }
  for (const size_t count : columnCounts) {
    cost.factorizationFlops +=
      static_cast<double>(count) * static_cast<double>(count);
  }
  return cost;
}

} // namespace pylimer_tools::utils
