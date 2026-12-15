#ifdef __APPLE__
// Avoid header symbol conflict between Eigen's lapacke.h and Apple Accelerate.h
#undef EIGEN_USE_LAPACKE
#undef EIGEN_USE_BLAS
#endif

#include "./SparseLDLTSolver.h"

#ifdef __APPLE__
#include <Eigen/AccelerateSupport>
#endif
#include <Eigen/SparseCholesky>
#include <stdexcept>

namespace pylimer_tools::utils {

struct SparseLDLTSolver::Impl
{
#ifdef __APPLE__
  using Solver = Eigen::AccelerateLDLT<Eigen::SparseMatrix<double>>;
#else
  using Solver = Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>>;
#endif
  Solver solver = Solver();
  bool computed = false;
};

SparseLDLTSolver::SparseLDLTSolver()
  : impl_(std::make_unique<Impl>())
{
}

SparseLDLTSolver::~SparseLDLTSolver() = default;
SparseLDLTSolver::SparseLDLTSolver(SparseLDLTSolver&& other) noexcept = default;
SparseLDLTSolver&
SparseLDLTSolver::operator=(SparseLDLTSolver&& other) noexcept = default;

bool
SparseLDLTSolver::compute(const Eigen::SparseMatrix<double>& A)
{
  impl_->solver.compute(A);
  impl_->computed = (impl_->solver.info() == Eigen::Success);
  return impl_->computed;
}

Eigen::MatrixXd
SparseLDLTSolver::solve(const Eigen::MatrixXd& B) const
{
  if (!impl_->computed) {
    throw std::runtime_error("SparseLDLTSolver::compute() must succeed first");
  }
  return impl_->solver.solve(B);
}

Eigen::VectorXd
SparseLDLTSolver::solve(const Eigen::VectorXd& b) const
{
  if (!impl_->computed) {
    throw std::runtime_error("SparseLDLTSolver::compute() must succeed first");
  }
  return impl_->solver.solve(b);
}

} // namespace pylimer_tools::utils
