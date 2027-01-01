#ifndef PYBIND_CALC_H
#define PYBIND_CALC_H

#include "../calc/Correlator.h"
#include "../calc/NormalModeAnalyzer.h"
#include "../entities/Universe.h"
#include "EnumRepr.h"
#include "GilRelease.h"

#include <pybind11/eigen.h>
#include <pybind11/native_enum.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <sstream>
#include <stdexcept>

namespace py = pybind11;
namespace pe = pylimer_tools::entities;
namespace calc = pylimer_tools::calc;

using namespace pylimer_tools::calc;
using pylimer_tools::bindings::enumRepr;
using pylimer_tools::bindings::ReleaseGil;

void
init_pylimer_bound_calc(py::module_& m)
{
  py::native_enum<calc::NormalModeSolver>(
    m,
    "NormalModeSolver",
    "enum.Enum",
    "Exact eigenvalue solver algorithms for normal mode analysis")
    .value("AUTO", calc::NormalModeSolver::AUTO)
    .value("DENSE_LAPACK", calc::NormalModeSolver::DENSE_LAPACK)
    .value("DENSE_EIGEN", calc::NormalModeSolver::DENSE_EIGEN)
    .value("SPARSE_SLICING", calc::NormalModeSolver::SPARSE_SLICING)
    .value("AMG_LOBPCG", calc::NormalModeSolver::AMG_LOBPCG)
    .value("CUDA", calc::NormalModeSolver::CUDA)
    .finalize();

  py::native_enum<calc::ComputeBackend>(m,
                                        "ComputeBackend",
                                        "enum.Enum",
                                        R"pbdoc(
    Hardware compute backend for approximate spectral methods.

    ``AUTO`` runs KPM, SLQ and the SLQ part of the Hybrid method on Metal for
    large networks, if available: from :math:`N = 10000` nodes with 12 or more
    CPU threads, down to :math:`N = 3000` with up to 3. ``METAL`` raises a ``ValueError``
    if Metal is not available. The Metal kernels work in ``float32``: SLQ does
    not resolve eigenvalues below about :math:`10^{-6}` times the largest
    diagonal entry (e.g. the slowest modes of strands of more than ~1000 beads);
    use ``CPU`` for those.

    For KPM on Apple Silicon, ``ComputeBackend.METAL`` enables GPU acceleration
    in ``float32`` precision (relative moment difference :math:`\sim 10^{-6}`–:math:`10^{-5}`,
    well below stochastic trace estimation variance). On an M3 Pro, the speedup
    over 12 CPU threads is ~2.5x for :math:`N = 3 \cdot 10^4` and ~4x for
    :math:`N \ge 10^5` nodes, while the CPU is faster for small networks.
    )pbdoc")
    .value("AUTO", calc::ComputeBackend::AUTO)
    .value("CPU", calc::ComputeBackend::CPU)
    .value("METAL", calc::ComputeBackend::METAL)
    .finalize();

  py::class_<SLQConfig, py::smart_holder>(
    m,
    "SLQConfig",
    py::module_local(),
    "Configuration for Stochastic Lanczos Quadrature (SLQ).")
    .def(
      py::init([](const size_t numSteps,
                  const size_t numRandomVectors,
                  const ComputeBackend backend,
                  const uint64_t seed) {
        return SLQConfig{ numSteps, numRandomVectors, backend, seed };
      }),
      py::arg("num_steps") = 200,
      py::arg("num_random_vectors") = 20,
      py::arg_v("backend", calc::ComputeBackend::AUTO, "ComputeBackend.AUTO"),
      py::arg("seed") = 42)
    .def_readwrite("num_steps", &SLQConfig::numSteps)
    .def_readwrite("num_random_vectors", &SLQConfig::numRandomVectors)
    .def_readwrite("backend", &SLQConfig::backend)
    .def_readwrite("seed", &SLQConfig::seed)
    .def(
      "__eq__",
      [](const SLQConfig& a, const SLQConfig& b) { return a == b; },
      py::is_operator())
    .def(py::pickle(
      [](const SLQConfig& c) {
        return py::make_tuple(
          c.numSteps, c.numRandomVectors, c.backend, c.seed);
      },
      [](const py::tuple& t) {
        if (t.size() != 4) {
          throw std::invalid_argument("Invalid pickle state for SLQConfig.");
        }
        return SLQConfig{ t[0].cast<decltype(SLQConfig::numSteps)>(),
                          t[1].cast<decltype(SLQConfig::numRandomVectors)>(),
                          t[2].cast<decltype(SLQConfig::backend)>(),
                          t[3].cast<decltype(SLQConfig::seed)>() };
      }))
    .def("__repr__", [](const SLQConfig& c) {
      std::ostringstream oss;
      oss << "SLQConfig(num_steps=" << c.numSteps
          << ", num_random_vectors=" << c.numRandomVectors
          << ", backend=" << enumRepr(c.backend) << ", seed=" << c.seed << ")";
      return oss.str();
    });

  py::class_<HybridConfig, py::smart_holder>(
    m,
    "HybridConfig",
    py::module_local(),
    "Configuration for Hybrid exact low-modes + deflated SLQ.")
    .def(
      py::init([](const size_t numSteps,
                  const size_t numRandomVectors,
                  const size_t numExactLowModes,
                  const ComputeBackend backend,
                  const uint64_t seed) {
        return HybridConfig{
          numSteps, numRandomVectors, numExactLowModes, backend, seed
        };
      }),
      py::arg("num_steps") = 200,
      py::arg("num_random_vectors") = 20,
      py::arg("num_exact_low_modes") = 100,
      py::arg_v("backend", calc::ComputeBackend::AUTO, "ComputeBackend.AUTO"),
      py::arg("seed") = 42)
    .def_readwrite("num_steps", &HybridConfig::numSteps)
    .def_readwrite("num_random_vectors", &HybridConfig::numRandomVectors)
    .def_readwrite("num_exact_low_modes", &HybridConfig::numExactLowModes)
    .def_readwrite("backend", &HybridConfig::backend)
    .def_readwrite("seed", &HybridConfig::seed)
    .def(
      "__eq__",
      [](const HybridConfig& a, const HybridConfig& b) { return a == b; },
      py::is_operator())
    .def(py::pickle(
      [](const HybridConfig& c) {
        return py::make_tuple(c.numSteps,
                              c.numRandomVectors,
                              c.numExactLowModes,
                              c.backend,
                              c.seed);
      },
      [](const py::tuple& t) {
        if (t.size() != 5) {
          throw std::invalid_argument("Invalid pickle state for HybridConfig.");
        }
        return HybridConfig{
          t[0].cast<decltype(HybridConfig::numSteps)>(),
          t[1].cast<decltype(HybridConfig::numRandomVectors)>(),
          t[2].cast<decltype(HybridConfig::numExactLowModes)>(),
          t[3].cast<decltype(HybridConfig::backend)>(),
          t[4].cast<decltype(HybridConfig::seed)>()
        };
      }))
    .def("__repr__", [](const HybridConfig& c) {
      std::ostringstream oss;
      oss << "HybridConfig(num_steps=" << c.numSteps
          << ", num_random_vectors=" << c.numRandomVectors
          << ", num_exact_low_modes=" << c.numExactLowModes
          << ", backend=" << enumRepr(c.backend) << ", seed=" << c.seed << ")";
      return oss.str();
    });

  py::class_<KPMConfig, py::smart_holder>(m,
                                          "KPMConfig",
                                          py::module_local(),
                                          R"pbdoc(
    Configuration for Kernel Polynomial Method (KPM) spectral approximation.

    On Apple Silicon, Metal GPU acceleration provides a ~4x speedup over
    12 CPU threads (M3 Pro) for networks with :math:`N \ge 10^5` nodes, while
    the CPU is faster for small ones. The Metal kernels run in
    ``float32`` precision (relative moment difference :math:`\sim 10^{-6}`–:math:`10^{-5}`,
    well below stochastic trace estimation variance). With the default
    ``backend=ComputeBackend.AUTO``, CPU is selected automatically for smaller
    networks and Metal for larger ones, see :class:`~pylimer_tools_cpp.ComputeBackend`.
    Use ``ComputeBackend.METAL`` to force Metal for any network size.
    )pbdoc")
    .def(
      py::init([](const size_t numMoments,
                  const size_t numRandomVectors,
                  const size_t numQuadraturePoints,
                  const size_t batchSize,
                  const ComputeBackend backend,
                  const uint64_t seed) {
        return KPMConfig{ numMoments, numRandomVectors, numQuadraturePoints,
                          batchSize,  backend,          seed };
      }),
      py::arg("num_moments") = 1024,
      py::arg("num_random_vectors") = 20,
      py::arg("num_quadrature_points") = 2048,
      py::arg("batch_size") = 4,
      py::arg_v("backend", calc::ComputeBackend::AUTO, "ComputeBackend.AUTO"),
      py::arg("seed") = 42)
    .def_readwrite("num_moments", &KPMConfig::numMoments)
    .def_readwrite("num_random_vectors", &KPMConfig::numRandomVectors)
    .def_readwrite("num_quadrature_points", &KPMConfig::numQuadraturePoints)
    .def_readwrite("batch_size", &KPMConfig::batchSize)
    .def_readwrite("backend", &KPMConfig::backend)
    .def_readwrite("seed", &KPMConfig::seed)
    .def(
      "__eq__",
      [](const KPMConfig& a, const KPMConfig& b) { return a == b; },
      py::is_operator())
    .def(py::pickle(
      [](const KPMConfig& c) {
        return py::make_tuple(c.numMoments,
                              c.numRandomVectors,
                              c.numQuadraturePoints,
                              c.batchSize,
                              c.backend,
                              c.seed);
      },
      [](const py::tuple& t) {
        if (t.size() != 6) {
          throw std::invalid_argument("Invalid pickle state for KPMConfig.");
        }
        return KPMConfig{ t[0].cast<decltype(KPMConfig::numMoments)>(),
                          t[1].cast<decltype(KPMConfig::numRandomVectors)>(),
                          t[2].cast<decltype(KPMConfig::numQuadraturePoints)>(),
                          t[3].cast<decltype(KPMConfig::batchSize)>(),
                          t[4].cast<decltype(KPMConfig::backend)>(),
                          t[5].cast<decltype(KPMConfig::seed)>() };
      }))
    .def("__repr__", [](const KPMConfig& c) {
      std::ostringstream oss;
      oss << "KPMConfig(num_moments=" << c.numMoments
          << ", num_random_vectors=" << c.numRandomVectors
          << ", num_quadrature_points=" << c.numQuadraturePoints
          << ", batch_size=" << c.batchSize
          << ", backend=" << enumRepr(c.backend) << ", seed=" << c.seed << ")";
      return oss.str();
    });

  py::class_<NormalModeSpectrum, py::smart_holder>(m,
                                                   "NormalModeSpectrum",
                                                   py::module_local(),
                                                   R"pbdoc(
    Immutable normal mode spectrum and viscoelastic observable evaluator.

    Represents any discrete or quadrature-weighted spectrum :math:`\{(\lambda_i, w_i)\}`.

    The observables are reduced Rouse sums over the modes with
    :math:`\lambda_i > 0`. With :math:`\lambda_i` the eigenvalues of the
    connectivity matrix in units of the spring constant :math:`K`, and
    :math:`\zeta` the friction coefficient per node, time and angular frequency
    are measured in units of :math:`\tau_0 = \zeta / K` and :math:`1/\tau_0`:

    .. math::

        G(t) &= \sum_i w_i e^{-2 \lambda_i t} \\
        G'(\omega) &= \sum_i w_i \frac{x_i^2}{1 + x_i^2}, \quad
        G''(\omega) = \sum_i w_i \frac{x_i}{1 + x_i^2}, \quad
        x_i = \frac{\omega}{2 \lambda_i}

    Multiply by :math:`k_B T / V` (:math:`V`: system volume) for a modulus in
    physical units. These sums only contain the relaxation of fluctuations, so
    :math:`G'(\omega \to 0) \to 0` even for a percolated network. The
    equilibrium modulus :math:`G_{eq}` (e.g. from
    :class:`~pylimer_tools_cpp.MEHPSimulator`) has to be added:

    .. math::

        G'_{total}(\omega) = G_{eq} + \frac{k_B T}{V} G'(\omega \tau_0)

    Approximate (SLQ, Hybrid, KPM) spectra contain the non-zero modes only,
    and their weights sum to the number of these modes.
    )pbdoc")
    .def(py::init<Eigen::VectorXd,
                  std::optional<Eigen::VectorXd>,
                  std::optional<Eigen::MatrixXd>,
                  bool,
                  std::optional<double>>(),
         R"pbdoc(
         Construct a NormalModeSpectrum from eigenvalues and optional weights/eigenvectors.

         :param eigenvalues: 1D array of eigenvalues
         :param weights: Optional 1D array of quadrature weights (defaults to all 1.0)
         :param eigenvectors: Optional 2D array of eigenvectors (columns correspond to modes)
         :param is_complete: Whether this spectrum covers all modes of the system
         :param zero_tolerance: Optional tolerance below which eigenvalues are clamped to zero
             (defaults to ``1e-12 * max_i(|lambda_i|)``, or ``1e-12`` if all are zero)
         )pbdoc",
         py::arg("eigenvalues"),
         py::arg("weights") = std::nullopt,
         py::arg("eigenvectors") = std::nullopt,
         py::arg("is_complete") = true,
         py::arg("zero_tolerance") = std::nullopt)
    .def_property_readonly("eigenvalues",
                           &NormalModeSpectrum::getEigenvalues,
                           "Eigenvalues of the spectrum.")
    .def_property_readonly("weights",
                           &NormalModeSpectrum::getWeights,
                           "Quadrature weights of the spectrum.")
    .def_property_readonly(
      "eigenvectors",
      &NormalModeSpectrum::getEigenvectors,
      "Eigenvectors matrix (columns are modes), or None if not computed.")
    .def_property_readonly("is_complete",
                           &NormalModeSpectrum::isComplete,
                           "Whether this spectrum is complete.")
    .def_property_readonly("num_modes",
                           &NormalModeSpectrum::getNumModes,
                           "Number of modes/quadrature nodes in the spectrum.")
    .def_property_readonly("num_zero_modes",
                           &NormalModeSpectrum::getNumZeroModes,
                           "Number of zero modes in the spectrum.")
    .def("__len__", &NormalModeSpectrum::getNumModes)
    .def("stress_autocorrelation",
         &NormalModeSpectrum::stressAutocorrelation,
         ReleaseGil(),
         R"pbdoc(
         Evaluate stress autocorrelation :math:`G(t)` (reduced units, see class).

         :param t: Time points at which to evaluate
         :return: Stress autocorrelation values
         )pbdoc",
         py::arg("t"))
    .def("storage_modulus",
         &NormalModeSpectrum::storageModulus,
         ReleaseGil(),
         R"pbdoc(
         Evaluate the storage modulus :math:`G'(\omega)` (without prefactor).

         :param omega: Angular frequencies
         :return: Storage modulus values
         )pbdoc",
         py::arg("omega"))
    .def("loss_modulus",
         &NormalModeSpectrum::lossModulus,
         ReleaseGil(),
         R"pbdoc(
         Evaluate the loss modulus :math:`G''(\omega)` (without prefactor).

         :param omega: Angular frequencies
         :return: Loss modulus values
         )pbdoc",
         py::arg("omega"))
    .def("moduli",
         &NormalModeSpectrum::moduli,
         ReleaseGil(),
         R"pbdoc(
         Evaluate both storage and loss moduli :math:`(G'(\omega), G''(\omega))`
         in a single pass.

         :param omega: Angular frequencies
         :return: Tuple of (storage_modulus, loss_modulus)
         )pbdoc",
         py::arg("omega"))
    .def("__repr__",
         [](const NormalModeSpectrum& s) -> std::string {
           std::ostringstream oss;
           oss << "NormalModeSpectrum(num_modes=" << s.getNumModes()
               << ", num_zero_modes=" << s.getNumZeroModes()
               << ", is_complete=" << (s.isComplete() ? "True" : "False")
               << ")";
           return oss.str();
         })
#ifdef CEREALIZABLE
    .def(py::pickle(
      [](const NormalModeSpectrum& s) {
        return py::make_tuple(
          py::bytes(pylimer_tools::utils::serializeToString(s)));
      },
      [](const py::tuple& t) {
        if (t.size() != 1) {
          throw std::invalid_argument(
            "Invalid pickle state for NormalModeSpectrum.");
        }
        const std::string in = t[0].cast<std::string>();
        return NormalModeSpectrum::fromString(in);
      }))
#endif
    ;

  py::class_<NormalModeAnalyzer, py::smart_holder>(m,
                                                   "NormalModeAnalyzer",
                                                   py::module_local(),
                                                   R"pbdoc(
    Stateless graph Laplacian builder and normal mode solver.

    Please cite :cite:t:`gusev_molecular_2024` if you use this method in your work.
    )pbdoc")
    .def(py::init<const std::vector<size_t>&,
                  const std::vector<size_t>&,
                  const std::vector<double>&,
                  size_t>(),
         ReleaseGil(),
         R"pbdoc(
         Initialize the NormalModeAnalyzer from bond/spring edge lists.

         :param spring_from: Starting node indices for springs/bonds
         :param spring_to: Ending node indices for springs/bonds
         :param weights: Per-spring weights (empty defaults to unit weight 1.0)
         :param num_nodes: Total number of nodes, to include isolated vertices (deduced if 0)
         )pbdoc",
         py::arg("spring_from"),
         py::arg("spring_to"),
         py::arg("weights") = std::vector<double>{},
         py::arg("num_nodes") = 0)
    .def_static("from_matrix",
                &NormalModeAnalyzer::fromMatrix,
                ReleaseGil(),
                R"pbdoc(
                Construct a NormalModeAnalyzer directly from a sparse Laplacian/connectivity matrix.

                :param matrix: Symmetric, finite sparse connectivity matrix. Rows need not sum to zero (e.g. for pinned nodes).
                :return: NormalModeAnalyzer instance
                )pbdoc",
                py::arg("matrix"))
    .def_static("from_universe",
                &NormalModeAnalyzer::fromUniverse,
                ReleaseGil(),
                R"pbdoc(
                Construct a NormalModeAnalyzer from a Universe's atom-bond graph.

                :param universe: Universe instance, whose bonds are springs of unit weight
                :param entanglements: Additional unit springs between pairs of atoms,
                    given by atom IDs (not vertex indices), e.g.
                    ``AtomPairEntanglements.pairs_of_atoms``. The universe is not modified.
                :return: NormalModeAnalyzer instance
                )pbdoc",
                py::arg("universe"),
                py::arg("entanglements") =
                  std::vector<std::pair<size_t, size_t>>{})
    .def_property_readonly("size",
                           &NormalModeAnalyzer::getSize,
                           "Dimension of the connectivity matrix.")
    .def_property_readonly("matrix",
                           &NormalModeAnalyzer::getMatrix,
                           "Assembled sparse connectivity matrix.")
    .def_property_readonly(
      "num_connected_components",
      &NormalModeAnalyzer::getNumConnectedComponents,
      "Number of connected components. Each component whose rows sum to zero "
      "contributes one zero mode; pinned components have none.")
    .def("solve_exact",
         &NormalModeAnalyzer::solveExact,
         ReleaseGil(),
         R"pbdoc(
         Compute exact eigenvalues (and optionally eigenvectors).

         :param solver: Solver algorithm (NormalModeSolver enum; default: NormalModeSolver.AUTO).
             For ``num_modes < size`` only ``AUTO`` and ``AMG_LOBPCG`` are possible; a full
             spectrum from ``AMG_LOBPCG`` is limited to 256 nodes per solved matrix; ``CUDA``
             requires a build with CUDA. Impossible requests raise a ``ValueError``.
         :param compute_eigenvectors: Whether to also compute eigenvectors (default: False)
         :param decompose_components: Whether to decompose into connected components (default: True). Ignored when ``num_modes < size``.
         :param num_modes: Optional number of smallest modes to compute via sparse eigensolver (Spectra or AMG-LOBPCG)
         :return: NormalModeSpectrum instance
         )pbdoc",
         py::arg_v(
           "solver", calc::NormalModeSolver::AUTO, "NormalModeSolver.AUTO"),
         py::arg("compute_eigenvectors") = false,
         py::arg("decompose_components") = true,
         py::arg("num_modes") = std::nullopt)
    // one overload per config, as pybind11-stubgen cannot resolve the names of
    // bound classes within a union
    .def(
      "solve_approx",
      [](const NormalModeAnalyzer& self, const py::none&) {
        return self.solveApprox();
      },
      ReleaseGil(),
      R"pbdoc(
      Compute an approximate normal mode spectrum using ``HybridConfig()``.

      Combines exact dense solves for small components (<= 64 nodes), exact
      analytical solves for unit-weight chains and rings, exact ``float64``
      shift-invert deflation of the lowest modes on larger components, and
      deflated SLQ for the remaining bulk spectrum. Above about
      :math:`2.7 \cdot 10^6` nodes, fewer than the default number of low modes
      are computed exactly, to limit the memory to a few GB.

      Pass :class:`SLQConfig` or :class:`KPMConfig` explicitly when only the
      bulk or high-frequency spectrum is needed (with pure SLQ, use
      ``ComputeBackend.CPU`` if very slow modes must be resolved).

      :return: NormalModeSpectrum instance
      )pbdoc",
      py::arg("config") = py::none())
    .def("solve_approx",
         py::overload_cast<const SLQConfig&>(&NormalModeAnalyzer::solveApprox,
                                             py::const_),
         ReleaseGil(),
         R"pbdoc(
      Compute an approximate normal mode spectrum using stochastic Lanczos
      quadrature.

      :param config: SLQConfig instance
      :return: NormalModeSpectrum instance
      )pbdoc",
         py::arg("config"))
    .def("solve_approx",
         py::overload_cast<const HybridConfig&>(
           &NormalModeAnalyzer::solveApprox, py::const_),
         ReleaseGil(),
         R"pbdoc(
      Compute an approximate normal mode spectrum, combining exact slow modes
      with a stochastic estimate of the remaining ones.

      :param config: HybridConfig instance
      :return: NormalModeSpectrum instance
      )pbdoc",
         py::arg("config"))
    .def("solve_approx",
         py::overload_cast<const KPMConfig&>(&NormalModeAnalyzer::solveApprox,
                                             py::const_),
         ReleaseGil(),
         R"pbdoc(
      Compute an approximate normal mode spectrum using the kernel polynomial
      method.

      :param config: KPMConfig instance
      :return: NormalModeSpectrum instance
      )pbdoc",
         py::arg("config"))
    .def("chebyshev_moments",
         &NormalModeAnalyzer::chebyshevMoments,
         ReleaseGil(),
         R"pbdoc(
         Compute Jackson-damped Chebyshev moments using KPM.

         On Apple Silicon, Metal GPU acceleration provides a ~4x speedup over
         12 CPU threads (M3 Pro) for networks with :math:`N \ge 10^5` nodes,
         while the CPU is faster for small ones. It runs in ``float32``
         precision (relative moment difference :math:`\sim 10^{-6}`–:math:`10^{-5}`,
         well below stochastic trace estimation variance). ``ComputeBackend.AUTO``
         automatically selects CPU for small and Metal for large networks, see
         :class:`~pylimer_tools_cpp.ComputeBackend`.

         :param config: KPMConfig instance
         :return: Vector of damped Chebyshev moments
         )pbdoc",
         py::arg_v("config", KPMConfig{}, "KPMConfig()"))
    .def("density_of_states",
         &NormalModeAnalyzer::densityOfStates,
         ReleaseGil(),
         R"pbdoc(
         Compute continuous density of states (DOS) on lambda_grid using KPM.

         :param lambda_grid: Eigenvalue points at which to evaluate DOS
         :param config: KPMConfig instance
         :return: Density of states values on the grid
         )pbdoc",
         py::arg("lambda_grid"),
         py::arg_v("config", KPMConfig{}, "KPMConfig()"))
    .def("__repr__",
         [](const NormalModeAnalyzer& a) -> std::string {
           std::ostringstream oss;
           oss << "NormalModeAnalyzer(size=" << a.getSize()
               << ", num_connected_components=" << a.getNumConnectedComponents()
               << ")";
           return oss.str();
         })
#ifdef CEREALIZABLE
    .def(py::pickle(
      [](const NormalModeAnalyzer& u) {
        return py::make_tuple(
          py::bytes(pylimer_tools::utils::serializeToString(u)));
      },
      [](const py::tuple& t) {
        if (t.size() != 1) {
          throw std::invalid_argument(
            "Invalid pickle state for NormalModeAnalyzer.");
        }
        const std::string in = t[0].cast<std::string>();
        return NormalModeAnalyzer::fromString(in);
      }));
#else
    ;
#endif

  py::class_<Correlator, py::smart_holder>(m,
                                           "Correlator",
                                           py::module_local(),
                                           R"pbdoc(
    Multi-tau scalar autocorrelator computing :math:`f(\tau) = \langle A(t) A(t + \tau) \rangle`.

    Uses a hierarchy of coarse-grained shift registers (Likhtman/Ramirez multi-tau algorithm)
    to evaluate time correlations across exponentially spanning lag times in O(1) amortized time per sample.
    )pbdoc")
    .def(py::init<unsigned int, unsigned int, unsigned int>(),
         R"pbdoc(
         Construct a multi-tau scalar Correlator.

         :param num_correlators: Number of hierarchical correlator levels (default: 32)
         :param p: Number of lag points per correlator level (default: 16)
         :param m: Averaging factor between consecutive levels; ``p`` must be a
                   multiple of ``m`` if ``num_correlators > 1`` (default: 2)
         )pbdoc",
         py::arg("num_correlators") = 32,
         py::arg("p") = 16,
         py::arg("m") = 2)
    .def("set_size",
         &Correlator::setsize,
         R"pbdoc(
         Reconfigure correlator dimensions and reset accumulated state.

         :param num_correlators: Number of hierarchical correlator levels (default: 32)
         :param p: Number of lag points per correlator level (default: 16)
         :param m: Averaging factor between consecutive levels (default: 2)
         )pbdoc",
         py::arg("num_correlators") = 32,
         py::arg("p") = 16,
         py::arg("m") = 2)
    .def("reset",
         &Correlator::reset,
         "Reset accumulated state while keeping the current correlator "
         "dimensions.")
    .def("add",
         &Correlator::add,
         R"pbdoc(
         Add a scalar observation.

         :param value: Finite scalar observation
         )pbdoc",
         py::arg("value"))
    .def("add_batch",
         &Correlator::addBatch,
         ReleaseGil(),
         R"pbdoc(
         Add a 1D array of scalar observations.

         :param values: 1D array of finite scalar observations
         )pbdoc",
         py::arg("values"))
    .def(
      "evaluate",
      [](const Correlator& c, const bool subtractSquaredMean) {
        Correlator::Result result = c.evaluate(subtractSquaredMean);
        return py::make_tuple(std::move(result.times),
                              std::move(result.correlation));
      },
      R"pbdoc(
         Evaluate the correlation function from all data added so far.

         :param subtract_squared_mean: If True, subtract the squared sample mean
             :math:`\langle A \rangle^2` from every value. This does not
             normalize the result by its value at lag zero.
         :return: Tuple ``(times, correlation)`` of arrays covering all
             populated lag times
         )pbdoc",
      py::arg("subtract_squared_mean") = false)
    .def_property_readonly("times",
                           &Correlator::getTimes,
                           "Lag times (in samples) populated so far.")
    .def_property_readonly(
      "correlation",
      &Correlator::getCorrelation,
      "Correlation :math:`\\langle A(t) A(t+\\tau) \\rangle` at the lags "
      "in :attr:`times`.")
    .def_property_readonly("num_correlators",
                           &Correlator::getNumCorrelators,
                           "Number of correlator levels configured.")
    .def_property_readonly("num_samples",
                           &Correlator::getNumSamples,
                           "Total number of samples added.")
    .def_property_readonly("mean", &Correlator::getMean, "Running sample mean.")
    .def_readonly(
      "p", &Correlator::p, "Number of lag points per correlator level.")
    .def_readonly(
      "m", &Correlator::m, "Averaging factor between consecutive levels.")
    .def("__repr__",
         [](const Correlator& c) -> std::string {
           std::ostringstream oss;
           oss << "Correlator(num_correlators=" << c.getNumCorrelators()
               << ", p=" << c.p << ", m=" << c.m
               << ", num_samples=" << c.getNumSamples() << ")";
           return oss.str();
         })
#ifdef CEREALIZABLE
    .def(py::pickle(
      [](const Correlator& c) {
        return py::make_tuple(
          py::bytes(pylimer_tools::utils::serializeToString(c)));
      },
      [](const py::tuple& t) {
        if (t.size() != 1) {
          throw std::invalid_argument("Invalid Correlator pickle state");
        }
        const std::string in = t[0].cast<std::string>();
        return Correlator::fromString(in);
      }));
#else
    ;
#endif

  py::class_<BatchedCorrelator, py::smart_holder>(m,
                                                  "BatchedCorrelator",
                                                  py::module_local(),
                                                  R"pbdoc(
    Batched multi-tau scalar autocorrelator operating on ``num_signals``
    synchronized signals simultaneously.

    Shares the exact same Ramirez/Likhtman multi-tau algorithm as
    :class:`Correlator`, storing the signal index contiguously in memory for
    SIMD vectorization and cache locality.
    )pbdoc")
    .def(py::init<size_t, unsigned int, unsigned int, unsigned int>(),
         R"pbdoc(
         Construct a BatchedCorrelator for ``num_signals`` synchronized signals.

         :param num_signals: Number of synchronized scalar signals (default: 1)
         :param num_correlators: Number of hierarchical correlator levels (default: 32)
         :param p: Number of lag points per correlator level (default: 16)
         :param m: Averaging factor between consecutive levels; ``p`` must be a
                   multiple of ``m`` if ``num_correlators > 1`` (default: 2)
         )pbdoc",
         py::arg("num_signals") = 1,
         py::arg("num_correlators") = 32,
         py::arg("p") = 16,
         py::arg("m") = 2)
    .def("set_size",
         &BatchedCorrelator::setsize,
         R"pbdoc(
         Reconfigure correlator dimensions and reset accumulated state.

         :param num_signals: Number of synchronized scalar signals
         :param num_correlators: Number of hierarchical correlator levels (default: 32)
         :param p: Number of lag points per correlator level (default: 16)
         :param m: Averaging factor between consecutive levels (default: 2)
         )pbdoc",
         py::arg("num_signals"),
         py::arg("num_correlators") = 32,
         py::arg("p") = 16,
         py::arg("m") = 2)
    .def("reset",
         &BatchedCorrelator::reset,
         "Reset accumulated state while keeping the current correlator "
         "dimensions.")
    .def("add",
         &BatchedCorrelator::add,
         R"pbdoc(
         Add a single synchronized observation vector of length ``num_signals``.

         :param values: 1D array of finite scalar observations
         )pbdoc",
         py::arg("values"))
    .def("add_batch",
         &BatchedCorrelator::addBatch,
         ReleaseGil(),
         R"pbdoc(
         Add a batch of observations of shape ``(n_steps, num_signals)``.

         C-contiguous float64 NumPy arrays are accepted without copying.

         :param values: 2D array of finite observations
         )pbdoc",
         py::arg("values"))
    .def(
      "evaluate",
      [](const BatchedCorrelator& c, const bool subtractSquaredMean) {
        BatchedCorrelator::Result result = c.evaluate(subtractSquaredMean);
        return py::make_tuple(std::move(result.times),
                              std::move(result.correlation));
      },
      R"pbdoc(
         Evaluate per-signal correlation functions from all data added so far.

         :param subtract_squared_mean: If True, subtract each signal's squared
             sample mean :math:`\langle A_s \rangle^2` from its curve.
         :return: Tuple ``(times, correlation)`` where ``correlation`` has shape
             ``(n_lags, num_signals)``
         )pbdoc",
      py::arg("subtract_squared_mean") = false)
    .def(
      "evaluate_mean",
      [](const BatchedCorrelator& c, const bool subtractSquaredMean) {
        Correlator::Result result = c.evaluateMean(subtractSquaredMean);
        return py::make_tuple(std::move(result.times),
                              std::move(result.correlation));
      },
      R"pbdoc(
         Evaluate the ensemble mean correlation across all signals at each lag.

         :param subtract_squared_mean: If True, subtract each signal's squared
             sample mean :math:`\langle A_s \rangle^2` before averaging across
             signals.
         :return: Tuple ``(times, correlation)`` of 1D arrays
         )pbdoc",
      py::arg("subtract_squared_mean") = false)
    .def_property_readonly("times",
                           &BatchedCorrelator::getTimes,
                           "Lag times (in samples) populated so far.")
    .def_property_readonly(
      "correlation",
      &BatchedCorrelator::getCorrelation,
      "Correlation matrix of shape ``(n_lags, num_signals)`` at the lags "
      "in :attr:`times`.")
    .def_property_readonly("num_signals",
                           &BatchedCorrelator::getNumSignals,
                           "Number of synchronized signals configured.")
    .def_property_readonly("num_correlators",
                           &BatchedCorrelator::getNumCorrelators,
                           "Number of correlator levels configured.")
    .def_property_readonly("num_samples",
                           &BatchedCorrelator::getNumSamples,
                           "Total number of samples added.")
    .def_property_readonly(
      "means", &BatchedCorrelator::getMeans, "Running sample mean per signal.")
    .def_readonly(
      "p", &BatchedCorrelator::p, "Number of lag points per correlator level.")
    .def_readonly("m",
                  &BatchedCorrelator::m,
                  "Averaging factor between consecutive levels.")
    .def("__repr__",
         [](const BatchedCorrelator& c) -> std::string {
           std::ostringstream oss;
           oss << "BatchedCorrelator(num_signals=" << c.getNumSignals()
               << ", num_correlators=" << c.getNumCorrelators() << ", p=" << c.p
               << ", m=" << c.m << ", num_samples=" << c.getNumSamples() << ")";
           return oss.str();
         })
#ifdef CEREALIZABLE
    .def(py::pickle(
      [](const BatchedCorrelator& c) {
        return py::make_tuple(
          py::bytes(pylimer_tools::utils::serializeToString(c)));
      },
      [](const py::tuple& t) {
        if (t.size() != 1) {
          throw std::invalid_argument("Invalid BatchedCorrelator pickle state");
        }
        const std::string in = t[0].cast<std::string>();
        return BatchedCorrelator::fromString(in);
      }));
#else
    ;
#endif
}

#endif /* PYBIND_CALC_H */
