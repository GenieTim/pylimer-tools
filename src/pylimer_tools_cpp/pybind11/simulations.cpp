#ifndef PYBIND_SIM_H
#define PYBIND_SIM_H

#include <chrono>
#include <functional>

#include "../entities/Universe.h"
#include "../entities/UniverseSerialization.h"
#include "../sim/DPDSimulator.h"
#include "../sim/MEHPForceEvaluator.h"
#include "../sim/MEHPLinearSystemSolver.h"
#include "../sim/MEHPNetwork.h"
#include "../sim/MEHPNonlinearOptimizationSolver.h"
#include "../sim/MEHPSimulator.h"
#include "../sim/MEHPSlipLinkRelaxationSolver.h"
#include "../sim/MEHPSolver.h"
#include "../sim/RouseBrownianSimulator.h"
#include "ArrayConversions.h"
#include "EnumRepr.h"
#include "GilRelease.h"

#include <algorithm>
#include <cassert>
#include <limits>
#include <memory>
#include <optional>
#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/native_enum.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace py = pybind11;
namespace pe = pylimer_tools::entities;

using namespace pylimer_tools::sim;
using pylimer_tools::bindings::defEigenVectorProperty;
using pylimer_tools::bindings::enumRepr;
using pylimer_tools::bindings::ReleaseGil;

namespace pylimer_tools::sim::mehp {
/**
 * @brief Copy spring vectors for a Python override, which may keep a reference
 * to them beyond the call. Read-only, since changes would not have any effect.
 */
[[nodiscard]] inline py::array_t<double>
toReadOnlyArray(const Eigen::VectorXd& values)
{
  return pylimer_tools::bindings::makeReadOnly(
    py::array_t<double>(values.size(), values.data()));
}

class PyMEHPForceEvaluator
  : public MEHPForceEvaluator
  , public py::trampoline_self_life_support
{
public:
  using MEHPForceEvaluator::MEHPForceEvaluator;

  ~PyMEHPForceEvaluator() override = default;

  [[nodiscard]] bool isLinear() const override
  {
    PYBIND11_OVERRIDE_NAME(bool, MEHPForceEvaluator, "is_linear", isLinear, );
  }

  [[nodiscard]] double getKappa() const override
  {
    PYBIND11_OVERRIDE_NAME(double, MEHPForceEvaluator, "get_kappa", getKappa, );
  }

  [[nodiscard]] double evaluateSpringEnergy(
    const Eigen::Vector3d& springVec,
    const double contourLength) const override
  {
    PYBIND11_OVERRIDE_PURE_NAME(double,
                                MEHPForceEvaluator,
                                "evaluate_spring_energy",
                                evaluateSpringEnergy,
                                springVec,
                                contourLength);
  }

  [[nodiscard]] Eigen::Vector3d evaluateSpringForce(
    const Eigen::Vector3d& springVec,
    const double contourLength) const override
  {
    PYBIND11_OVERRIDE_PURE_NAME(Eigen::Vector3d,
                                MEHPForceEvaluator,
                                "evaluate_spring_force",
                                evaluateSpringForce,
                                springVec,
                                contourLength);
  }

  [[nodiscard]] Eigen::Matrix3d evaluateSpringStiffness(
    const Eigen::Vector3d& springVec,
    const double contourLength) const override
  {
    PYBIND11_OVERRIDE_NAME(Eigen::Matrix3d,
                           MEHPForceEvaluator,
                           "evaluate_spring_stiffness",
                           evaluateSpringStiffness,
                           springVec,
                           contourLength);
  }

  [[nodiscard]] double evaluateStressContribution(
    const Eigen::Vector3d& springVec,
    const size_t i,
    const size_t j,
    const double contourLength) const override
  {
    PYBIND11_OVERRIDE_NAME(double,
                           MEHPForceEvaluator,
                           "evaluate_stress_contribution",
                           evaluateStressContribution,
                           springVec,
                           i,
                           j,
                           contourLength);
  }

  [[nodiscard]] double evaluateNetworkEnergyAndGradientUnchecked(
    const MEHPNetwork& net,
    const Eigen::VectorXd& springVectors,
    const bool is2D,
    double* const grad) const override
  {
    py::gil_scoped_acquire gil;
    const py::function override =
      py::get_override(static_cast<const MEHPForceEvaluator*>(this),
                       "evaluate_network_energy_and_gradient");
    if (override) {
      const py::object result = override(
        std::cref(net), toReadOnlyArray(springVectors), is2D, grad != nullptr);
      if (!py::isinstance<py::tuple>(result)) {
        throw std::runtime_error(
          "evaluate_network_energy_and_gradient must return a tuple of "
          "(energy, gradient)");
      }
      const py::tuple t = result.cast<py::tuple>();
      if (t.size() != 2) {
        throw std::runtime_error(
          "evaluate_network_energy_and_gradient must return a tuple of "
          "(energy, gradient)");
      }
      const double energy = t[0].cast<double>();
      if (grad != nullptr) {
        if (t[1].is_none()) {
          throw std::runtime_error(
            "evaluate_network_energy_and_gradient returned None for gradient "
            "when compute_gradient=True");
        }
        // a Ref would dangle if the conversion needed a temporary array
        const Eigen::VectorXd gradVec = t[1].cast<Eigen::VectorXd>();
        const size_t expectedSize = 3 * net.nrOfLinks;
        if (static_cast<size_t>(gradVec.size()) != expectedSize) {
          throw std::runtime_error("Gradient size mismatch: expected " +
                                   std::to_string(expectedSize) + ", got " +
                                   std::to_string(gradVec.size()));
        }
        Eigen::Map<Eigen::VectorXd>(
          grad, static_cast<Eigen::Index>(expectedSize)) = gradVec;
      }
      return energy;
    }
    return MEHPForceEvaluator::evaluateNetworkEnergyAndGradientUnchecked(
      net, springVectors, is2D, grad);
  }

  [[nodiscard]] Eigen::Matrix3d evaluateStressTensor(
    const MEHPNetwork& net,
    const Eigen::VectorXd& springVectors,
    const double volume,
    const bool is2D) const override
  {
    INVALIDARG_EXP_IFN(std::isfinite(volume) && volume > 0.0,
                       "Volume must be finite and positive.");
    INVALIDARG_EXP_IFN(
      springVectors.size() == static_cast<Eigen::Index>(3 * net.nrOfSprings) &&
        springVectors.allFinite(),
      "springVectors must have finite entries of size 3 * net.nrOfSprings.");
    py::gil_scoped_acquire gil;
    const py::function override = py::get_override(
      static_cast<const MEHPForceEvaluator*>(this), "evaluate_stress_tensor");
    if (override) {
      Eigen::Matrix3d stress =
        override(std::cref(net), toReadOnlyArray(springVectors), volume, is2D)
          .cast<Eigen::Matrix3d>();
      if (is2D) {
        stress.row(2).setZero();
        stress.col(2).setZero();
      }
      return stress;
    }
    return MEHPForceEvaluator::evaluateStressTensor(
      net, springVectors, volume, is2D);
  }

  // Not overridable in Python. The default implementations call a Python method
  // for each spring: hold the GIL for the whole loop, as re-acquiring it each
  // time can take a full switch interval (5 ms) if other threads are busy.
  [[nodiscard]] Eigen::VectorXd evaluateNetworkHessianVectorProduct(
    const MEHPNetwork& net,
    const Eigen::VectorXd& u,
    const Eigen::VectorXd& v,
    const bool is2D) const override
  {
    const py::gil_scoped_acquire gil;
    return MEHPForceEvaluator::evaluateNetworkHessianVectorProduct(
      net, u, v, is2D);
  }

  [[nodiscard]] double evaluateNetworkEnergyGradientAndTension(
    const MEHPNetwork& net,
    const Eigen::VectorXd& springVectors,
    const bool is2D,
    double* const grad,
    double* const linkTension) const override
  {
    const py::gil_scoped_acquire gil;
    return MEHPForceEvaluator::evaluateNetworkEnergyGradientAndTension(
      net, springVectors, is2D, grad, linkTension);
  }

  [[nodiscard]] std::vector<Eigen::Matrix3d> evaluateNetworkBlockDiagonal(
    const MEHPNetwork& net,
    const Eigen::VectorXd& u,
    const bool is2D) const override
  {
    const py::gil_scoped_acquire gil;
    return MEHPForceEvaluator::evaluateNetworkBlockDiagonal(net, u, is2D);
  }
};
} // namespace pylimer_tools::sim::mehp

namespace {
/** @brief Whether Ctrl+C or another signal raised a Python exception. */
[[nodiscard]] bool
pythonSignalPending()
{
  const py::gil_scoped_acquire gil;
  return PyErr_CheckSignals() != 0;
}

[[noreturn]] void
throwPendingPythonError()
{
  const py::gil_scoped_acquire gil;
  throw py::error_already_set();
}

/**
 * @brief Callbacks for solvers and simulators running without the GIL.
 *
 * They ask as often as in every iteration, but acquiring the GIL can take a
 * full switch interval (5 ms) if other threads are busy. Thus, check only now
 * and then.
 */
[[nodiscard]] pylimer_tools::sim::mehp::MEHPSolveCallbacks
makePythonInterruptCallbacks()
{
  pylimer_tools::sim::mehp::MEHPSolveCallbacks callbacks;
  callbacks.shouldInterrupt =
    [lastCheckTime = std::chrono::steady_clock::now()]() mutable -> bool {
    constexpr std::chrono::milliseconds maxTimeBetweenChecks{ 100 };
    const std::chrono::steady_clock::time_point now =
      std::chrono::steady_clock::now();
    if (now - lastCheckTime < maxTimeBetweenChecks) {
      return false;
    }
    lastCheckTime = now;
    return pythonSignalPending();
  };
  callbacks.cleanupInterrupt = throwPendingPythonError;
  return callbacks;
}

/**
 * @brief Wrap a time-stepping method of the RouseBrownianSimulator to run
 * without the GIL, but to still react to Ctrl+C (or other signals).
 */
template<typename Result, typename... Args>
auto
interruptible(Result (RouseBrownianSimulator::*method)(Args...))
{
  return [method](RouseBrownianSimulator& simulator, Args... args) -> Result {
    simulator.setPollCallback([callbacks = makePythonInterruptCallbacks()]() {
      if (callbacks.shouldInterrupt()) {
        callbacks.cleanupInterrupt();
      }
    });
    const py::gil_scoped_release release;
    return (simulator.*method)(args...);
  };
}

/** Documentation of the `u` arguments bound through InPlaceDisplacements */
constexpr const char* IN_PLACE_U_DOC = R"pbdoc(

:param u: Displacements (writeable, one-dimensional float64 array), updated in-place.
          If links are removed, the leading ``3 * net.nr_of_links`` entries are the
          displacements of the remaining links, and all others are set to NaN.
:raises TypeError: If ``u`` is not a float64 array
:raises ValueError: If ``u`` is read-only or not one-dimensional
)pbdoc";

/**
 * @brief Displacements to be updated in-place in the caller's NumPy array.
 *
 * Bind the array with `noconvert()`: writing to a converted copy would drop the
 * update silently.
 */
class InPlaceDisplacements
{
public:
  explicit InPlaceDisplacements(py::array_t<double> targetArray)
    : target(std::move(targetArray))
  {
    if (this->target.ndim() != 1) {
      throw std::invalid_argument(
        "u must be one-dimensional to be updated in-place, but has " +
        std::to_string(this->target.ndim()) + " dimensions.");
    }
    if (!this->target.writeable()) {
      throw std::invalid_argument(
        "u is updated in-place, but the array is read-only.");
    }
    this->values = this->target.cast<Eigen::VectorXd>();
  }

  [[nodiscard]] Eigen::VectorXd& get() { return this->values; }

  void writeBack()
  {
    py::detail::unchecked_mutable_reference<double, 1> out =
      this->target.mutable_unchecked<1>();
    if (this->values.size() > out.shape(0)) {
      throw std::runtime_error("Displacements must not grow.");
    }
    for (py::ssize_t i = 0; i < out.shape(0); ++i) {
      out(i) = i < this->values.size()
                 ? this->values[i]
                 : std::numeric_limits<double>::quiet_NaN();
    }
  }

private:
  py::array_t<double> target;
  Eigen::VectorXd values;
};

[[nodiscard]] pylimer_tools::sim::mehp::MEHPSolveResult
solveWithPythonDisplacements(
  const pylimer_tools::sim::mehp::MEHPSolver& solver,
  pylimer_tools::sim::mehp::MEHPNetwork& net,
  const py::array_t<double>& u,
  const pylimer_tools::sim::mehp::MEHPForceEvaluator& forceEvaluator,
  const bool is2D)
{
  InPlaceDisplacements displacements(u);
  pylimer_tools::sim::mehp::MEHPSolveResult result;
  {
    const py::gil_scoped_release release;
    result = solver.solve(net,
                          displacements.get(),
                          forceEvaluator,
                          is2D,
                          makePythonInterruptCallbacks());
  }
  displacements.writeBack();
  return result;
}

[[nodiscard]] py::str
solverRepr(const py::object& self)
{
  return py::str("{}(config={!r})")
    .format(py::type::of(self).attr("__name__"), self.attr("config"));
}

template<typename ClassType>
void
bindSlipLinkInsertionMethods(ClassType& cls,
                             const char* addName,
                             const char* randomAddName)
{
  cls
    .def(addName,
         py::overload_cast<const pylimer_tools::topo::entanglement_detection::
                             StrandPairEntanglements&,
                           bool>(&mehp::MEHPSimulator::addSlipLinks),
         ReleaseGil(),
         "Insert merged slip-links from StrandPairEntanglements.",
         py::arg("entanglements"),
         py::arg("clamp_alpha") = false)
    .def(addName,
         py::overload_cast<const std::vector<size_t>&,
                           const std::vector<size_t>&,
                           const Eigen::VectorXd&,
                           const Eigen::VectorXd&,
                           const Eigen::VectorXd&,
                           const std::vector<double>&,
                           const std::vector<double>&,
                           bool>(&mehp::MEHPSimulator::addSlipLinks),
         ReleaseGil(),
         "Insert merged slip-links at explicit fractional contour positions.",
         py::arg("strand_idx_1"),
         py::arg("strand_idx_2"),
         py::arg("x"),
         py::arg("y"),
         py::arg("z"),
         py::arg("alpha_1"),
         py::arg("alpha_2"),
         py::arg("clamp_alpha") = false)
    .def(addName,
         py::overload_cast<const std::vector<size_t>&,
                           const std::vector<size_t>&,
                           const Eigen::VectorXd&,
                           const Eigen::VectorXd&,
                           const Eigen::VectorXd&,
                           bool>(&mehp::MEHPSimulator::addSlipLinks),
         ReleaseGil(),
         "Insert merged slip-links at strand midpoints (alpha = 0.5).",
         py::arg("strand_idx_1"),
         py::arg("strand_idx_2"),
         py::arg("x"),
         py::arg("y"),
         py::arg("z"),
         py::arg("clamp_alpha") = false)
    .def(randomAddName,
         &mehp::MEHPSimulator::randomlyAddSlipLinks,
         ReleaseGil(),
         "Randomly sample and insert slip-links on the current network.",
         py::arg("nr_of_entanglements_to_sample"),
         py::arg("cutoff") = 2.0,
         py::arg("min_nr_of_entanglements") = 0,
         py::arg("same_strand_cutoff") = mehp::DEFAULT_SAME_STRAND_CUTOFF,
         py::arg("seed") = "",
         py::arg("clamp_alpha") = false);
}
} // namespace

void
init_pylimer_bound_sim(py::module_& m)
{
  ////////////////////////////////////////////////////////////////
  // MARK: Output Quantities

  py::native_enum<ComputedIntValues>(
    m, "ComputedIntValues", "enum.IntEnum", "Integer output quantities")
#define X(e, n)                                                                \
  .value(#e, ComputedIntValues::e, "Results in the output column " #n ".")
    COMPUTED_INT_VALUES
#undef X
      .finalize();

  py::native_enum<ComputedDoubleValues>(m,
                                        "ComputedDoubleValues",
                                        "enum.IntEnum",
                                        R"pbdoc(
          Floating point output quantities.

          The sign of the ``PRESSURE`` and ``STRESS_*`` quantities differs between the simulators:
          :class:`DPDSimulator` reports the pressure tensor :math:`\mathbf{P} = -\boldsymbol{\sigma}`
          (positive in compression), :class:`MEHPSimulator` the Cauchy stress
          :math:`+\boldsymbol{\sigma}` (positive in tension).
     )pbdoc")
#define X(e, n)                                                                \
  .value(#e, ComputedDoubleValues::e, "Results in the output column " #n ".")
    COMPUTED_DOUBLE_VALUES
#undef X
      .finalize();

  py::class_<OutputConfiguration, py::smart_holder>(m,
                                                    "OutputConfiguration",
                                                    py::module_local(),
                                                    R"pbdoc(
     A configuration object to configure the output values and frequency
     for simulation classes in this package.

     This class specifies which quantities to output and how often to write them
     during simulations.
    )pbdoc")
    .def(py::init<>(),
         R"pbdoc(
          Create a new OutputConfiguration instance.

          :return: A new OutputConfiguration object with default settings
         )pbdoc")
    .def_readwrite("int_values",
                   &OutputConfiguration::intValues,
                   R"pbdoc(
                    List of integer-valued quantities to output.
                    
                    Use :class:`~pylimer_tools_cpp.ComputedIntValues` enum to specify which integer quantities
                    should be computed and written to output.
                   )pbdoc")
    .def_readwrite("double_values",
                   &OutputConfiguration::doubleValues,
                   R"pbdoc(
                    List of double-valued quantities to output.
                    
                    Use :class:`~pylimer_tools_cpp.ComputedDoubleValues` enum to specify which floating-point quantities
                    should be computed and written to output.
                   )pbdoc")
    .def_readwrite("use_every",
                   &OutputConfiguration::useEvery,
                   R"pbdoc(
     For autocorrelation and averaging, how often to include values.

     Use a value of 1 to take average of or autocorrelate, respectively,
     all values encountered during the simulation or optimization procedure.
     )pbdoc")
    .def_readwrite("append",
                   &OutputConfiguration::append,
                   R"pbdoc(
     Whether to append to the file or truncate it
     )pbdoc")
    .def_readwrite("filename",
                   &OutputConfiguration::filename,
                   R"pbdoc(
      The path and name of the file to write to.
      An empty string (``""``) or ``"stdio"`` writes to standard output (console).
     )pbdoc")
    .def_readwrite("output_every",
                   &OutputConfiguration::outputEvery,
                   R"pbdoc(
     How often to write the values to the output.
     For averages, this value also says how many values will be averaged.
     )pbdoc")
    .def("__repr__",
         [](const OutputConfiguration& cfg) -> std::string {
           std::ostringstream oss;
           oss << "OutputConfiguration(filename='" << cfg.filename
               << "', use_every=" << cfg.useEvery
               << ", output_every=" << cfg.outputEvery
               << ", append=" << (cfg.append ? "True" : "False") << ")";
           return oss.str();
         })
    .def(py::pickle(
      [](const OutputConfiguration& cfg) {
        return py::make_tuple(cfg.intValues,
                              cfg.doubleValues,
                              cfg.useEvery,
                              cfg.append,
                              cfg.filename,
                              cfg.outputEvery);
      },
      [](const py::tuple& t) {
        if (t.size() != 6) {
          throw std::invalid_argument(
            "Invalid state tuple size for OutputConfiguration (expected 6).");
        }
        OutputConfiguration cfg;
        cfg.intValues = t[0].cast<decltype(cfg.intValues)>();
        cfg.doubleValues = t[1].cast<decltype(cfg.doubleValues)>();
        cfg.useEvery = t[2].cast<decltype(cfg.useEvery)>();
        cfg.append = t[3].cast<bool>();
        cfg.filename = t[4].cast<std::string>();
        cfg.outputEvery = t[5].cast<decltype(cfg.outputEvery)>();
        return cfg;
      }));

  /**
   * ////////////////////////////////////////////////////////////////
   * MEHP
   * ////////////////////////////////////////////////////////////////
   */

  py::native_enum<mehp::ExitReason>(m,
                                    "ExitReason",
                                    "enum.IntEnum",
                                    R"pbdoc(
An enum representing the reason for exiting
the simulation or optimization procedure.)pbdoc")
#define X(e, n) .value(#e, mehp::ExitReason::e, "Exit reason: " #n ".")
    EXIT_REASONS
#undef X
      .finalize();

  m.def("inverse_langevin",
        &mehp::langevin_inv,
        R"pbdoc(
     A somewhat accurate (for :math:`x \in (-1, 1)`) implementation of the inverse Langevin function.

     Source: https://scicomp.stackexchange.com/a/30251

     :param x: Input value in the range (-1, 1)
     :return: Inverse Langevin function value
  )pbdoc",
        py::arg("x"));

  ////////////////////////////////////////////////////////////////
  // MARK: Configuration Enums
  py::native_enum<mehp::StructureSimplificationMode>(
    m,
    "StructureSimplificationMode",
    "enum.Enum",
    "How the structure shall be simplified during the optimization in order to "
    "remove non-trapped entanglement links.")
#define X(e, name)                                                             \
  .value(STRINGINFY(e), mehp::StructureSimplificationMode::e, name)
    STRUCTURE_SIMPLIFICATION_MODES
#undef X
      .finalize();

  py::native_enum<mehp::LinkSwappingMode>(
    m,
    "LinkSwappingMode",
    "enum.Enum",
    "How slip-links may act when they reach each-other or even a crosslink.")
#define X(e, name) .value(STRINGINFY(e), mehp::LinkSwappingMode::e, name)
    LINK_SWAPPING_MODES
#undef X
      .finalize();

  py::native_enum<mehp::SLESolver>(
    m,
    "SLESolver",
    "enum.Enum",
    "Solver for sparse linear equation systems.\n\n"
    "Notes on ``METAL_CG`` (Apple Silicon GPU):\n"
    "  Beneficial for large 3D polymer networks (N_links >= 15,000-30,000) at "
    "moderate tolerances (``residual_reduction >= 1e-6``), delivering "
    "~1.4x-3.3x "
    "speedup over CPU ``CONJUGATE_GRADIENT`` via float32 3D-block "
    "Jacobi-preconditioned CG. For smaller networks or tighter tolerances "
    "(``< 1e-6``), CPU ``CONJUGATE_GRADIENT`` (or ``ACCELERATE_LDLT`` on "
    "small/medium networks) is recommended; ``METAL_CG`` automatically "
    "polishes "
    "in CPU float64 if the float32 residual floor is insufficient.")
#define X(e, name) .value(STRINGINFY(e), mehp::SLESolver::e, name)
    SLE_SOLVERS
#undef X
      .finalize();

  py::native_enum<mehp::EntanglementMode>(
    m,
    "EntanglementMode",
    "enum.Enum",
    "Representation of topological entanglements in an MEHP network.")
    .value("NONE",
           mehp::EntanglementMode::NONE,
           "Phantom network (crosslinks only).")
    .value(
      "MERGED_LINKS",
      mehp::EntanglementMode::MERGED_LINKS,
      "Entanglement links lie directly on strand contour (no extra spring).")
    .value("SPRING",
           mehp::EntanglementMode::SPRING,
           "Entangled beads coupled by compliant Hookean spring.")
    .finalize();

  py::native_enum<mehp::SlipMode>(
    m,
    "SlipMode",
    "enum.Enum",
    "Mobility of entanglement links along polymer strands.")
    .value("FIXED",
           mehp::SlipMode::FIXED,
           "Entanglement links remain fixed at initial strand positions.")
    .value("SLIDING",
           mehp::SlipMode::SLIDING,
           "Entanglement links can slide along polymer strands.")
    .finalize();

  py::native_enum<mehp::SlipLinkRelaxationMethod>(
    m,
    "SlipLinkRelaxationMethod",
    "enum.Enum",
    "Coordinate/partition update strategy for slip-link relaxation.")
    .value("GAUSS_SEIDEL",
           mehp::SlipLinkRelaxationMethod::GAUSS_SEIDEL,
           "Gauss-Seidel local mean-position and partition sweeps.")
    .value("ANDERSON_ACCELERATED",
           mehp::SlipLinkRelaxationMethod::ANDERSON_ACCELERATED,
           "Anderson-accelerated (DIIS) fixed-point relaxation.")
    .value("ALTERNATING_AMG",
           mehp::SlipLinkRelaxationMethod::ALTERNATING_AMG,
           "Alternating global SA-AMG coordinate solves and closed-form "
           "partition updates.")
    .finalize();

  py::native_enum<mehp::NonConvergenceBehaviour>(
    m,
    "NonConvergenceBehaviour",
    "enum.Enum",
    "What an MEHPSolver does if it stops without reaching mechanical "
    "equilibrium.")
    .value(
      "THROW", mehp::NonConvergenceBehaviour::THROW, "Raise a RuntimeError.")
    .value("RETURN",
           mehp::NonConvergenceBehaviour::RETURN,
           "Return, reporting the failure in the exit reason.")
    .finalize();

  py::native_enum<mehp::NonlinearSolverAlgorithm>(
    m,
    "NonlinearSolverAlgorithm",
    "enum.Enum",
    "Algorithms for nonlinear MEHP force relaxation.")
    .value("NEWTON_CG",
           mehp::NonlinearSolverAlgorithm::NEWTON_CG,
           "Matrix-free 3x3 block-Jacobi preconditioned Newton-CG.")
    .value("LD_MMA",
           mehp::NonlinearSolverAlgorithm::LD_MMA,
           "NLopt LD_MMA algorithm.")
    .value("LD_LBFGS",
           mehp::NonlinearSolverAlgorithm::LD_LBFGS,
           "NLopt LD_LBFGS algorithm.")
    .value("LD_SLSQP",
           mehp::NonlinearSolverAlgorithm::LD_SLSQP,
           "NLopt LD_SLSQP algorithm.")
    .value("LD_TNEWTON",
           mehp::NonlinearSolverAlgorithm::LD_TNEWTON,
           "NLopt LD_TNEWTON algorithm.")
    .value("LD_TNEWTON_RESTART",
           mehp::NonlinearSolverAlgorithm::LD_TNEWTON_RESTART,
           "NLopt LD_TNEWTON_RESTART algorithm.")
    .value("LD_TNEWTON_PRECOND",
           mehp::NonlinearSolverAlgorithm::LD_TNEWTON_PRECOND,
           "NLopt LD_TNEWTON_PRECOND algorithm.")
    .value("LD_TNEWTON_PRECOND_RESTART",
           mehp::NonlinearSolverAlgorithm::LD_TNEWTON_PRECOND_RESTART,
           "NLopt LD_TNEWTON_PRECOND_RESTART algorithm.")
    .value("LD_VAR1",
           mehp::NonlinearSolverAlgorithm::LD_VAR1,
           "NLopt LD_VAR1 algorithm.")
    .value("LD_VAR2",
           mehp::NonlinearSolverAlgorithm::LD_VAR2,
           "NLopt LD_VAR2 algorithm.")
    .value("LN_SBPLX",
           mehp::NonlinearSolverAlgorithm::LN_SBPLX,
           "NLopt LN_SBPLX algorithm.")
    .value("LN_BOBYQA",
           mehp::NonlinearSolverAlgorithm::LN_BOBYQA,
           "NLopt LN_BOBYQA algorithm.")
    .value("LN_NELDERMEAD",
           mehp::NonlinearSolverAlgorithm::LN_NELDERMEAD,
           "NLopt LN_NELDERMEAD algorithm.")
    .value("LN_COBYLA",
           mehp::NonlinearSolverAlgorithm::LN_COBYLA,
           "NLopt LN_COBYLA algorithm.")
    .value("LN_NEWUOA",
           mehp::NonlinearSolverAlgorithm::LN_NEWUOA,
           "NLopt LN_NEWUOA algorithm.")
    .value("LN_NEWUOA_BOUND",
           mehp::NonlinearSolverAlgorithm::LN_NEWUOA_BOUND,
           "NLopt LN_NEWUOA_BOUND algorithm.")
    .value("LN_PRAXIS",
           mehp::NonlinearSolverAlgorithm::LN_PRAXIS,
           "NLopt LN_PRAXIS algorithm.")
    .value("GN_DIRECT",
           mehp::NonlinearSolverAlgorithm::GN_DIRECT,
           "NLopt GN_DIRECT algorithm.")
    .value("GN_CRS2_LM",
           mehp::NonlinearSolverAlgorithm::GN_CRS2_LM,
           "NLopt GN_CRS2_LM algorithm.")
    .value("GD_STOGO",
           mehp::NonlinearSolverAlgorithm::GD_STOGO,
           "NLopt GD_STOGO algorithm.")
    .finalize();

  ////////////////////////////////////////////////////////////////
  // MARK: Canonical MEHP Network
  py::class_<mehp::MEHPNetwork, py::smart_holder> mehpNetworkClass(
    m,
    "MEHPNetwork",
    R"pbdoc(
      Canonical polymer network representation shared across MEHP linear-system,
      slip-link relaxation, and nonlinear optimization solvers.

      The array properties are read-only copies; assign a whole array to change them.
    )pbdoc");
  mehpNetworkClass.def(py::init<>(), "Construct an empty MEHPNetwork.")
    .def_static(
      "from_universe",
      &mehp::MEHPNetwork::fromUniverse,
      ReleaseGil(),
      R"pbdoc(
        Build a canonical MEHPNetwork from an atomistic Universe using DFS strand contraction.

        :param universe: Atomistic polymer Universe.
        :param entanglements: Optional pre-sampled atom-pair entanglements.
        :param crosslinker_type: Atom type identifying crosslinker beads.
        :param entanglement_mode: Entanglement representation mode.
        :param keep_2functional_crosslinkers: Keep degree-2 crosslinkers as explicit network nodes.
        :param remove_primary_loops: Remove polymer primary loops upon construction.
        :param assume_box_large_enough: Whether springs can be evaluated with minimum-image PBC without baked offsets.
        :return: Constructed MEHPNetwork.
      )pbdoc",
      py::arg("universe"),
      py::arg_v(
        "entanglements",
        pylimer_tools::topo::entanglement_detection::AtomPairEntanglements(),
        "AtomPairEntanglements()"),
      py::arg("crosslinker_type") = 2,
      py::arg_v("entanglement_mode",
                mehp::EntanglementMode::MERGED_LINKS,
                "EntanglementMode.MERGED_LINKS"),
      py::kw_only(),
      py::arg("keep_2functional_crosslinkers") = false,
      py::arg("remove_primary_loops") = false,
      py::arg("assume_box_large_enough") = false)
    .def_static("from_universe_with_random_entanglements",
                &mehp::MEHPNetwork::fromUniverseWithRandomEntanglements,
                ReleaseGil(),
                R"pbdoc(
        Sample random entanglements from an atomistic Universe and build a canonical MEHPNetwork.

        :param universe: Atomistic polymer Universe.
        :param nr_of_entanglements_to_sample: Target number of entanglements to sample.
        :param upper_sampling_cutoff: Upper distance cutoff for pair sampling.
        :param lower_sampling_cutoff: Lower distance cutoff for pair sampling.
        :param min_nr_of_entanglements: Minimum entanglements required; raises if fewer are found.
        :param same_strand_cutoff: Minimum chemical distance for same-strand pairs (default: 3.0).
        :param seed: PRNG seed string (empty for random seed).
        :param crosslinker_type: Atom type identifying crosslinker beads.
        :param entanglement_mode: Entanglement representation mode.
        :param ignore_crosslinks: Exclude crosslinker beads as entanglement targets when True.
        :param filtering_mode: Filtering mode for entanglement sampling (default: EntanglementFilteringMode.NONE).
        :param keep_2functional_crosslinkers: Keep degree-2 crosslinkers as explicit nodes.
        :param remove_primary_loops: Remove polymer primary loops upon construction.
        :param assume_box_large_enough: Assume box large enough for minimum-image PBC.
        :return: Constructed MEHPNetwork.
      )pbdoc",
                py::arg("universe"),
                py::arg("nr_of_entanglements_to_sample"),
                py::arg("upper_sampling_cutoff"),
                py::kw_only(),
                py::arg("lower_sampling_cutoff") = 0.0,
                py::arg("min_nr_of_entanglements") = 0,
                py::arg("same_strand_cutoff") =
                  mehp::DEFAULT_SAME_STRAND_CUTOFF,
                py::arg("seed") = "",
                py::arg("crosslinker_type") = 2,
                py::arg_v("entanglement_mode",
                          mehp::EntanglementMode::MERGED_LINKS,
                          "EntanglementMode.MERGED_LINKS"),
                py::arg("ignore_crosslinks") = true,
                py::arg_v("filtering_mode",
                          pylimer_tools::topo::entanglement_detection::
                            EntanglementFilteringMode::NONE,
                          "EntanglementFilteringMode.NONE"),
                py::arg("keep_2functional_crosslinkers") = false,
                py::arg("remove_primary_loops") = false,
                py::arg("assume_box_large_enough") = false)
    .def_static(
      "from_crosslinker_universe",
      &mehp::MEHPNetwork::fromCrosslinkerUniverse,
      ReleaseGil(),
      R"pbdoc(
        Build a canonical MEHPNetwork from a coarse-grained CrosslinkerUniverse and optional StrandPairEntanglements.

        :param box: Simulation box.
        :param crosslinker_universe: Crosslinker & strand representation.
        :param entanglements: Optional pre-sampled strand-pair entanglements.
        :param entanglement_mode: Entanglement representation mode.
        :param remove_dangling_chains: Omit dangling chains when True.
        :param include_free_chains: Include free chains also with EntanglementMode.NONE (they are always included with the other modes).
        :param remove_primary_loops: Remove polymer primary loops upon construction.
        :param assume_box_large_enough: Assume box large enough for minimum-image PBC.
        :return: Constructed MEHPNetwork.
      )pbdoc",
      py::arg("box"),
      py::arg("crosslinker_universe"),
      py::arg_v(
        "entanglements",
        pylimer_tools::topo::entanglement_detection::StrandPairEntanglements(),
        "StrandPairEntanglements()"),
      py::arg_v("entanglement_mode",
                mehp::EntanglementMode::MERGED_LINKS,
                "EntanglementMode.MERGED_LINKS"),
      py::kw_only(),
      py::arg("remove_dangling_chains") = false,
      py::arg("include_free_chains") = false,
      py::arg("remove_primary_loops") = false,
      py::arg("assume_box_large_enough") = false)
    .def_readwrite("nr_of_links", &mehp::MEHPNetwork::nrOfLinks)
    .def_readwrite("nr_of_nodes", &mehp::MEHPNetwork::nrOfNodes)
    .def_readwrite("nr_of_strands", &mehp::MEHPNetwork::nrOfStrands)
    .def_readwrite("nr_of_springs", &mehp::MEHPNetwork::nrOfSprings)
    .def_readonly("L", &mehp::MEHPNetwork::L)
    .def_readonly("box_halfs", &mehp::MEHPNetwork::boxHalfs)
    .def_readonly("vol", &mehp::MEHPNetwork::vol)
    .def_property_readonly(
      "box",
      [](const mehp::MEHPNetwork& self) -> pe::Box { return self.box; },
      "Copy of the simulation box; use :meth:`deform_to` to change it.");
  defEigenVectorProperty(
    mehpNetworkClass, "coordinates", &mehp::MEHPNetwork::coordinates);
  defEigenVectorProperty(mehpNetworkClass,
                         "spring_contour_length",
                         &mehp::MEHPNetwork::springContourLength);
  defEigenVectorProperty(mehpNetworkClass,
                         "strand_contour_length",
                         &mehp::MEHPNetwork::strandContourLength);
  defEigenVectorProperty(mehpNetworkClass,
                         "spring_partitions",
                         &mehp::MEHPNetwork::springPartitions);
  defEigenVectorProperty(
    mehpNetworkClass, "spring_index_a", &mehp::MEHPNetwork::springIndexA);
  defEigenVectorProperty(
    mehpNetworkClass, "spring_index_b", &mehp::MEHPNetwork::springIndexB);
  defEigenVectorProperty(
    mehpNetworkClass, "spring_box_offset", &mehp::MEHPNetwork::springBoxOffset);
  defEigenVectorProperty(mehpNetworkClass,
                         "strand_index_of_spring",
                         &mehp::MEHPNetwork::strandIndexOfSpring);
  defEigenVectorProperty(mehpNetworkClass,
                         "link_is_entanglement",
                         &mehp::MEHPNetwork::linkIsEntanglement);
  defEigenVectorProperty(mehpNetworkClass,
                         "spring_is_entanglement",
                         &mehp::MEHPNetwork::springIsEntanglement);
  defEigenVectorProperty(
    mehpNetworkClass, "old_atom_ids", &mehp::MEHPNetwork::oldAtomIds);
  defEigenVectorProperty(
    mehpNetworkClass, "old_atom_types", &mehp::MEHPNetwork::oldAtomTypes);
  defEigenVectorProperty(mehpNetworkClass,
                         "nr_of_crosslink_swaps_endured",
                         &mehp::MEHPNetwork::nrOfCrosslinkSwapsEndured);
  mehpNetworkClass
    .def_readwrite("assume_box_large_enough",
                   &mehp::MEHPNetwork::assumeBoxLargeEnough)
    .def_readwrite("assume_complete", &mehp::MEHPNetwork::assumeComplete)
    .def_readwrite("mean_spring_contour_length",
                   &mehp::MEHPNetwork::meanSpringContourLength)
    .def_readwrite("mean_strand_contour_length",
                   &mehp::MEHPNetwork::meanStrandContourLength)
    .def_readwrite("default_bond_length", &mehp::MEHPNetwork::defaultBondLength)
    .def_readwrite("default_r02", &mehp::MEHPNetwork::defaultR02)
    .def_readwrite("link_indices_of_strand",
                   &mehp::MEHPNetwork::linkIndicesOfStrand)
    .def_readwrite("spring_indices_of_strand",
                   &mehp::MEHPNetwork::springIndicesOfStrand)
    .def_readwrite("strand_indices_of_link",
                   &mehp::MEHPNetwork::strandIndicesOfLink)
    .def("validate",
         &mehp::MEHPNetwork::validate,
         "Validate network dimensions, index mappings, and contour invariants.",
         py::arg("u") = Eigen::VectorXd())
    .def("deform_to",
         py::overload_cast<const pe::Box&>(&mehp::MEHPNetwork::deformTo),
         "Affinely deform network coordinates and baked box offsets to "
         "target_box.",
         py::arg("target_box"))
    .def(
      "deform_to",
      [](mehp::MEHPNetwork& self,
         const pe::Box& targetBox,
         const py::array_t<double>& u) {
        InPlaceDisplacements displacements(u);
        self.deformTo(targetBox, displacements.get());
        displacements.writeBack();
      },
      (std::string("Affinely deform network coordinates, displacements u, and "
                   "baked box offsets to target_box.") +
       IN_PLACE_U_DOC)
        .c_str(),
      py::arg("target_box"),
      py::arg("u").noconvert())
    .def("evaluate_spring_vectors",
         &mehp::MEHPNetwork::evaluateSpringVectors,
         "Evaluate all flattened spring end-to-end vectors (size 3 * "
         "nr_of_springs).",
         py::arg("u"),
         py::arg("is_2d") = false)
    .def("evaluate_spring_lengths",
         &mehp::MEHPNetwork::evaluateSpringLengths,
         "Evaluate Euclidean lengths of all springs.",
         py::arg("u"),
         py::arg("is_2d") = false)
    .def("find_active_springs",
         &mehp::MEHPNetwork::findActiveSprings,
         "Return boolean mask of active springs.",
         py::arg("u"),
         py::arg("tolerance") = 1e-3,
         py::arg("is_2d") = false)
    .def("find_active_strands",
         &mehp::MEHPNetwork::findActiveStrands,
         "Return boolean mask of active strands.",
         py::arg("u"),
         py::arg("tolerance") = 1e-3,
         py::arg("is_2d") = false)
    .def("find_active_strands_in_dir",
         &mehp::MEHPNetwork::findActiveStrandsInDir,
         "Return boolean mask of strands elastically active along Cartesian "
         "axis dir.",
         py::arg("u"),
         py::arg("dir"),
         py::arg("tolerance") = 1e-3,
         py::arg("is_2d") = false)
    .def("compute_active_weight_fraction",
         &mehp::MEHPNetwork::computeActiveWeightFraction,
         "Compute the weight fraction of active strands.",
         py::arg("u"),
         py::arg("tolerance") = 1e-3,
         py::arg("is_2d") = false)
    .def("compute_soluble_weight_fraction",
         &mehp::MEHPNetwork::computeSolubleWeightFraction,
         "Compute the weight fraction of soluble strands.",
         py::arg("u"),
         py::arg("tolerance") = 1e-3,
         py::arg("is_2d") = false)
    .def("compute_dangling_weight_fraction",
         &mehp::MEHPNetwork::computeDanglingWeightFraction,
         "Compute the weight fraction of dangling strands.",
         py::arg("u"),
         py::arg("tolerance") = 1e-3,
         py::arg("is_2d") = false)
    .def("get_gamma_factors",
         &mehp::MEHPNetwork::getGammaFactors,
         "Compute per-spring phantom/affine Gamma factors ``|r_i|^2 / (N_i * "
         "b02)``.",
         py::arg("u"),
         py::arg("b02") = -1.0,
         py::arg("is_2d") = false)
    .def(
      "get_gamma_factors_in_dir",
      [](const mehp::MEHPNetwork& self,
         const Eigen::VectorXd& u,
         const pe::Axis dir,
         const double b02,
         const bool is2D) -> Eigen::VectorXd {
        return self.getGammaFactorsInDir(u, b02, dir, is2D);
      },
      "Compute per-spring directional Gamma factors ``r_{i,dir}^2 / (N_i * "
      "b02)`` along Cartesian axis dir.",
      py::arg("u"),
      py::arg("dir"),
      py::arg("b02") = -1.0,
      py::arg("is_2d") = false)
    .def("get_gamma_factor",
         &mehp::MEHPNetwork::getGammaFactor,
         R"pbdoc(
Compute the average topological Gamma factor ``sum(gamma_factors) / denom``.

:param u: Displacement vector.
:param b02: Mean-squared bond length :math:`b_0^2` (defaults to network bond length squared).
:param nr_of_chains: Denominator for averaging. When ``< 1`` (default ``-1``), divides by
                     ``nr_of_strands`` — note that in ``EntanglementMode.SPRING``,
                     ``nr_of_strands`` includes entanglement coupling springs. Pass ``1`` (or
                     sum ``get_gamma_factors``) for the unnormalized sum ``sum(gamma_factors)``.
:param is_2d: Whether to evaluate in 2D.
)pbdoc",
         py::arg("u"),
         py::arg("b02") = -1.0,
         py::arg("nr_of_chains") = -1,
         py::arg("is_2d") = false)
    .def("get_crosslinker_verse",
         &mehp::MEHPNetwork::getCrosslinkerVerse,
         "Reconstruct a coarse-grained Universe of crosslinker nodes bonded by "
         "polymer strands.",
         py::arg("u") = Eigen::VectorXd(),
         ReleaseGil())
    .def("get_spring_indices_of_link",
         &mehp::MEHPNetwork::getSpringIndicesOfLink,
         "Return all active spring indices incident to link_idx.",
         py::arg("link_idx"))
    .def(
      "simplify",
      [](mehp::MEHPNetwork& self,
         const py::array_t<double>& u,
         const mehp::StructureSimplificationMode mode,
         const double tolerance,
         const bool is2D,
         const double breakingLength) -> size_t {
        InPlaceDisplacements displacements(u);
        size_t removed = 0;
        {
          const py::gil_scoped_release release;
          removed = self.simplify(
            displacements.get(), mode, tolerance, is2D, breakingLength);
        }
        displacements.writeBack();
        return removed;
      },
      (std::string("Run iterative topology simplification until convergence.") +
       IN_PLACE_U_DOC)
        .c_str(),
      py::arg("u").noconvert(),
      py::arg("mode"),
      py::arg("tolerance") = 1e-9,
      py::arg("is_2d") = false,
      py::arg("breaking_length") = -1.0)
    .def("__repr__",
         [](const mehp::MEHPNetwork& net) -> std::string {
           std::ostringstream oss;
           oss << "MEHPNetwork(nr_of_links=" << net.nrOfLinks
               << ", nr_of_nodes=" << net.nrOfNodes
               << ", nr_of_strands=" << net.nrOfStrands
               << ", nr_of_springs=" << net.nrOfSprings
               << ", assume_box_large_enough="
               << (net.assumeBoxLargeEnough ? "True" : "False") << ")";
           return oss.str();
         })
#ifdef CEREALIZABLE
    .def(py::pickle(
      [](const mehp::MEHPNetwork& net) {
        return py::make_tuple(
          py::bytes(pylimer_tools::utils::serializeToString(net)));
      },
      [](const py::tuple& t) {
        if (t.size() != 1) {
          throw std::runtime_error("Invalid pickle state for MEHPNetwork.");
        }
        std::string in = t[0].cast<std::string>();
        mehp::MEHPNetwork net;
        pylimer_tools::utils::deserializeFromString(net, in);
        return net;
      }))
#endif
    ;

  ////////////////////////////////////////////////////////////////
  // MARK: Force Evaluators
  py::class_<mehp::MEHPForceEvaluator,
             mehp::PyMEHPForceEvaluator,
             py::smart_holder>(m,
                               "MEHPForceEvaluator",
                               R"pbdoc(
      Stateless constitutive model interface for evaluating spring energies, forces,
      stiffnesses, and virial stress tensors in MEHP networks.

      To create a custom force evaluator in Python, subclass this class and implement:

      - :meth:`evaluate_spring_energy`: Compute strain energy for one spring
      - :meth:`evaluate_spring_force`: Compute force vector for one spring

      The ``net`` passed to overridden methods is only valid during the call; the
      (read-only) arrays may be kept.
    )pbdoc")
    .def(py::init<>())
    .def(
      "is_linear",
      &mehp::MEHPForceEvaluator::isLinear,
      "Indicate whether the constitutive force law is linear in displacement.")
    .def("get_kappa",
         &mehp::MEHPForceEvaluator::getKappa,
         "Return the spring stiffness parameter kappa.")
    .def("evaluate_spring_energy",
         &mehp::MEHPForceEvaluator::evaluateSpringEnergy,
         "Evaluate strain energy of a single spring.",
         py::arg("spring_vec"),
         py::arg("contour_length"))
    .def("evaluate_spring_force",
         &mehp::MEHPForceEvaluator::evaluateSpringForce,
         "Evaluate spring force vector dE/d(spring_vec) for a single spring.",
         py::arg("spring_vec"),
         py::arg("contour_length"))
    .def("evaluate_spring_stiffness",
         &mehp::MEHPForceEvaluator::evaluateSpringStiffness,
         "Evaluate 3x3 tangent stiffness matrix dF/d(spring_vec) for a single "
         "spring.",
         py::arg("spring_vec"),
         py::arg("contour_length"))
    .def("evaluate_stress_contribution",
         &mehp::MEHPForceEvaluator::evaluateStressContribution,
         "Evaluate the (i, j) virial stress contribution of a single spring.",
         py::arg("spring_vec"),
         py::arg("i"),
         py::arg("j"),
         py::arg("contour_length"))
    .def(
      "evaluate_network_energy_and_gradient",
      [](const mehp::MEHPForceEvaluator& self,
         const mehp::MEHPNetwork& net,
         const Eigen::VectorXd& springVectors,
         const bool is2D,
         const bool computeGradient)
        -> std::pair<double, std::optional<Eigen::VectorXd>> {
        std::optional<Eigen::VectorXd> gradient;
        if (computeGradient) {
          gradient =
            Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
        }
        const double energy = self.evaluateNetworkEnergyAndGradient(
          net,
          springVectors,
          is2D,
          gradient.has_value() ? gradient->data() : nullptr);
        return { energy, std::move(gradient) };
      },
      R"pbdoc(
        Evaluate total network elastic energy and optional link gradient.

        :param net: Network topology and contour lengths.
        :param spring_vectors: Flattened spring vectors (size 3 * nr_of_springs).
        :param is_2d: If True, treat the system as planar (ignore z components).
        :param compute_gradient: If True, compute and return link gradient ndarray.
        :return: Tuple (energy, gradient_or_none).
      )pbdoc",
      py::arg("net"),
      py::arg("spring_vectors"),
      py::arg("is_2d") = false,
      py::arg("compute_gradient") = true,
      ReleaseGil())
    .def("evaluate_stress_tensor",
         &mehp::MEHPForceEvaluator::evaluateStressTensor,
         "Evaluate the 3x3 virial stress tensor for the network.",
         py::arg("net"),
         py::arg("spring_vectors"),
         py::arg("volume"),
         py::arg("is_2d") = false,
         ReleaseGil())
    .def("evaluate_network_hessian_vector_product",
         &mehp::MEHPForceEvaluator::evaluateNetworkHessianVectorProduct,
         "Evaluate the network Hessian-vector product H(u) * v.",
         py::arg("net"),
         py::arg("u"),
         py::arg("v"),
         py::arg("is_2d") = false,
         ReleaseGil())
    .def("evaluate_network_block_diagonal",
         &mehp::MEHPForceEvaluator::evaluateNetworkBlockDiagonal,
         "Evaluate per-link 3x3 diagonal blocks of the network Hessian.",
         py::arg("net"),
         py::arg("u"),
         py::arg("is_2d") = false,
         ReleaseGil());

  py::class_<mehp::HookeanForceEvaluator,
             mehp::MEHPForceEvaluator,
             py::smart_holder>(m,
                               "HookeanForceEvaluator",
                               R"pbdoc(
      Linear Gaussian (Hookean) spring constitutive evaluator:
      :math:`E_s = \frac{\kappa}{2 N_s} \|\Delta\mathbf{r}_s\|^2`.

      :param kappa: Spring stiffness prefactor (>= 0).
    )pbdoc")
    .def(py::init<double>(), py::arg("kappa") = 1.0)
    .def("__repr__",
         [](const mehp::HookeanForceEvaluator& self) -> std::string {
           std::ostringstream oss;
           oss << "HookeanForceEvaluator(kappa=" << self.getKappa() << ")";
           return oss.str();
         })
    .def(py::pickle(
      [](const mehp::HookeanForceEvaluator& self) {
        return py::make_tuple(self.getKappa());
      },
      [](const py::tuple& t) {
        if (t.size() != 1) {
          throw std::runtime_error(
            "Invalid pickle state for HookeanForceEvaluator.");
        }
        return mehp::HookeanForceEvaluator(t[0].cast<double>());
      }));

  py::class_<mehp::NonGaussianSpringForceEvaluator,
             mehp::MEHPForceEvaluator,
             py::smart_holder>(m,
                               "NonGaussianSpringForceEvaluator",
                               R"pbdoc(
      Non-Gaussian freely-jointed-chain (inverse Langevin) spring evaluator.

      :param kappa: Stiffness parameter (>= 0).
      :param l: Kuhn segment length (> 0).
    )pbdoc")
    .def(py::init<double, double>(), py::arg("kappa") = 1.0, py::arg("l") = 1.0)
    .def_property_readonly(
      "l",
      &mehp::NonGaussianSpringForceEvaluator::getSegmentLength,
      "Kuhn segment length l.")
    .def("get_segment_length",
         &mehp::NonGaussianSpringForceEvaluator::getSegmentLength,
         "Return the Kuhn segment length l.")
    .def("__repr__",
         [](const mehp::NonGaussianSpringForceEvaluator& self) -> std::string {
           std::ostringstream oss;
           oss << "NonGaussianSpringForceEvaluator(kappa=" << self.getKappa()
               << ", l=" << self.getSegmentLength() << ")";
           return oss.str();
         })
    .def(py::pickle(
      [](const mehp::NonGaussianSpringForceEvaluator& self) {
        return py::make_tuple(self.getKappa(), self.getSegmentLength());
      },
      [](const py::tuple& t) {
        if (t.size() != 2) {
          throw std::runtime_error(
            "Invalid pickle state for NonGaussianSpringForceEvaluator.");
        }
        return mehp::NonGaussianSpringForceEvaluator(t[0].cast<double>(),
                                                     t[1].cast<double>());
      }));

  ////////////////////////////////////////////////////////////////
  // MARK: Solver Configs, Result, and Solvers
  py::class_<mehp::MEHPLinearSolverConfig, py::smart_holder>(
    m,
    "MEHPLinearSolverConfig",
    "Configuration for the sparse linear-system MEHP equilibrium solver.\n\n"
    "When selecting ``solver=SLESolver.METAL_CG`` on Apple Silicon, GPU "
    "acceleration is beneficial for large 3D polymer networks "
    "(N_links >= 15,000-30,000) at moderate tolerances "
    "(``residual_reduction >= 1e-6``), offering ~1.4x-3.3x speedup over CPU "
    "``CONJUGATE_GRADIENT`` via float32 3D-block Jacobi-preconditioned CG. "
    "For smaller networks or tighter tolerances (``< 1e-6``), prefer CPU "
    "``CONJUGATE_GRADIENT`` (or ``ACCELERATE_LDLT`` on small/medium networks); "
    "``METAL_CG`` automatically polishes in CPU float64 when the float32 "
    "residual floor is insufficient.")
    .def(
      py::init([](const mehp::SLESolver solver,
                  const mehp::StructureSimplificationMode simplificationMode,
                  const double inactiveRemovalCutoff,
                  const double residualReduction,
                  const int maxIterations,
                  const double springBreakingLength,
                  const double inPlaceRebuildThreshold,
                  const int cgFallbackMaxIterations,
                  const double gradientDescentLearningRate,
                  const mehp::SlipMode slipMode,
                  const size_t autoAmgMinNrOfLinks,
                  const mehp::NonConvergenceBehaviour nonConvergenceBehaviour) {
        return mehp::MEHPLinearSolverConfig{ solver,
                                             simplificationMode,
                                             inactiveRemovalCutoff,
                                             residualReduction,
                                             maxIterations,
                                             springBreakingLength,
                                             inPlaceRebuildThreshold,
                                             cgFallbackMaxIterations,
                                             gradientDescentLearningRate,
                                             slipMode,
                                             autoAmgMinNrOfLinks,
                                             nonConvergenceBehaviour };
      }),
      py::arg_v("solver", mehp::SLESolver::DEFAULT, "SLESolver.DEFAULT"),
      py::arg_v("simplification_mode",
                mehp::StructureSimplificationMode::NO_SIMPLIFICATION,
                "StructureSimplificationMode.NO_SIMPLIFICATION"),
      py::kw_only(),
      py::arg("inactive_removal_cutoff") = 1e-6,
      py::arg("residual_reduction") = 1e-9,
      py::arg("max_iterations") = 50000,
      py::arg("spring_breaking_length") = -1.0,
      py::arg("in_place_rebuild_threshold") = 0.15,
      py::arg("cg_fallback_max_iterations") = 20000,
      py::arg("gradient_descent_learning_rate") = 0.01,
      py::arg_v("slip_mode", mehp::SlipMode::FIXED, "SlipMode.FIXED"),
      py::arg("auto_amg_min_nr_of_links") = 300000,
      py::arg_v("non_convergence_behaviour",
                mehp::NonConvergenceBehaviour::THROW,
                "NonConvergenceBehaviour.THROW"))
    .def_readwrite("solver", &mehp::MEHPLinearSolverConfig::solver)
    .def_readwrite("simplification_mode",
                   &mehp::MEHPLinearSolverConfig::simplificationMode)
    .def_readwrite("inactive_removal_cutoff",
                   &mehp::MEHPLinearSolverConfig::inactiveRemovalCutoff)
    .def_readwrite("residual_reduction",
                   &mehp::MEHPLinearSolverConfig::residualReduction)
    .def_readwrite("max_iterations",
                   &mehp::MEHPLinearSolverConfig::maxIterations)
    .def_readwrite("spring_breaking_length",
                   &mehp::MEHPLinearSolverConfig::springBreakingLength)
    .def_readwrite("in_place_rebuild_threshold",
                   &mehp::MEHPLinearSolverConfig::inPlaceRebuildThreshold)
    .def_readwrite("cg_fallback_max_iterations",
                   &mehp::MEHPLinearSolverConfig::cgFallbackMaxIterations)
    .def_readwrite("gradient_descent_learning_rate",
                   &mehp::MEHPLinearSolverConfig::gradientDescentLearningRate)
    .def_readwrite("slip_mode", &mehp::MEHPLinearSolverConfig::slipMode)
    .def_readwrite("auto_amg_min_nr_of_links",
                   &mehp::MEHPLinearSolverConfig::autoAmgMinNrOfLinks,
                   "With ``solver`` ``DEFAULT`` or ``AUTO``, networks with at "
                   "least this many links are solved with ``AMG_PCG``, smaller "
                   "ones with ``CONJUGATE_GRADIENT``.")
    .def_readwrite("non_convergence_behaviour",
                   &mehp::MEHPLinearSolverConfig::nonConvergenceBehaviour)
    .def("__repr__",
         [](const mehp::MEHPLinearSolverConfig& c) -> std::string {
           std::ostringstream oss;
           oss << "MEHPLinearSolverConfig(solver=" << enumRepr(c.solver)
               << ", simplification_mode=" << enumRepr(c.simplificationMode)
               << ", residual_reduction=" << c.residualReduction
               << ", max_iterations=" << c.maxIterations
               << ", slip_mode=" << enumRepr(c.slipMode)
               << ", non_convergence_behaviour="
               << enumRepr(c.nonConvergenceBehaviour) << ")";
           return oss.str();
         })
    .def(py::pickle(
      [](const mehp::MEHPLinearSolverConfig& c) {
        return py::make_tuple(c.solver,
                              c.simplificationMode,
                              c.inactiveRemovalCutoff,
                              c.residualReduction,
                              c.maxIterations,
                              c.springBreakingLength,
                              c.inPlaceRebuildThreshold,
                              c.cgFallbackMaxIterations,
                              c.gradientDescentLearningRate,
                              c.slipMode,
                              c.autoAmgMinNrOfLinks,
                              c.nonConvergenceBehaviour);
      },
      [](const py::tuple& t) {
        if (t.size() != 12) {
          throw std::invalid_argument(
            "Invalid pickle state for MEHPLinearSolverConfig.");
        }
        return mehp::MEHPLinearSolverConfig{
          t[0].cast<mehp::SLESolver>(),
          t[1].cast<mehp::StructureSimplificationMode>(),
          t[2].cast<double>(),
          t[3].cast<double>(),
          t[4].cast<int>(),
          t[5].cast<double>(),
          t[6].cast<double>(),
          t[7].cast<int>(),
          t[8].cast<double>(),
          t[9].cast<mehp::SlipMode>(),
          t[10].cast<size_t>(),
          t[11].cast<mehp::NonConvergenceBehaviour>()
        };
      }));

  py::class_<mehp::MEHPSlipLinkSolverConfig, py::smart_holder>(
    m,
    "MEHPSlipLinkSolverConfig",
    "Configuration for alternating coordinate/partition slip-link relaxation.")
    .def(
      py::init([](const long int maxNrOfSteps,
                  const double xtol,
                  const double initialResidualToUse,
                  const mehp::StructureSimplificationMode simplificationMode,
                  const double inactiveRemovalCutoff,
                  const bool doInnerIterations,
                  const mehp::LinkSwappingMode linkSwappingMode,
                  const int swappingFrequency,
                  const double oneOverSpringPartitionUpperLimit,
                  const int nrOfCrosslinkSwapsAllowedPerSlipLink,
                  const mehp::SlipMode slipMode,
                  const double springBreakingLength,
                  const mehp::SlipLinkRelaxationMethod method,
                  const mehp::NonConvergenceBehaviour nonConvergenceBehaviour) {
        return mehp::MEHPSlipLinkSolverConfig{
          maxNrOfSteps,
          xtol,
          initialResidualToUse,
          simplificationMode,
          inactiveRemovalCutoff,
          doInnerIterations,
          linkSwappingMode,
          swappingFrequency,
          oneOverSpringPartitionUpperLimit,
          nrOfCrosslinkSwapsAllowedPerSlipLink,
          slipMode,
          springBreakingLength,
          method,
          nonConvergenceBehaviour
        };
      }),
      py::arg("max_nr_of_steps") = 50000,
      py::arg("xtol") = 1e-5,
      py::kw_only(),
      py::arg("initial_residual_to_use") = -1.0,
      py::arg_v("simplification_mode",
                mehp::StructureSimplificationMode::NO_SIMPLIFICATION,
                "StructureSimplificationMode.NO_SIMPLIFICATION"),
      py::arg("inactive_removal_cutoff") = 1e-3,
      py::arg("do_inner_iterations") = false,
      py::arg_v("link_swapping_mode",
                mehp::LinkSwappingMode::NO_SWAPPING,
                "LinkSwappingMode.NO_SWAPPING"),
      py::arg("swapping_frequency") = 10,
      py::arg("one_over_spring_partition_upper_limit") = 1.0,
      py::arg("nr_of_crosslink_swaps_allowed_per_sliplink") = -1,
      py::arg_v("slip_mode", mehp::SlipMode::SLIDING, "SlipMode.SLIDING"),
      py::arg("spring_breaking_length") = -1.0,
      py::arg_v("method",
                mehp::SlipLinkRelaxationMethod::GAUSS_SEIDEL,
                "SlipLinkRelaxationMethod.GAUSS_SEIDEL"),
      py::arg_v("non_convergence_behaviour",
                mehp::NonConvergenceBehaviour::THROW,
                "NonConvergenceBehaviour.THROW"))
    .def_readwrite("max_nr_of_steps",
                   &mehp::MEHPSlipLinkSolverConfig::maxNrOfSteps)
    .def_readwrite("xtol", &mehp::MEHPSlipLinkSolverConfig::xtol)
    .def_readwrite("initial_residual_to_use",
                   &mehp::MEHPSlipLinkSolverConfig::initialResidualToUse)
    .def_readwrite("simplification_mode",
                   &mehp::MEHPSlipLinkSolverConfig::simplificationMode)
    .def_readwrite("inactive_removal_cutoff",
                   &mehp::MEHPSlipLinkSolverConfig::inactiveRemovalCutoff)
    .def_readwrite("do_inner_iterations",
                   &mehp::MEHPSlipLinkSolverConfig::doInnerIterations)
    .def_readwrite("link_swapping_mode",
                   &mehp::MEHPSlipLinkSolverConfig::linkSwappingMode)
    .def_readwrite("swapping_frequency",
                   &mehp::MEHPSlipLinkSolverConfig::swappingFrequency)
    .def_readwrite(
      "one_over_spring_partition_upper_limit",
      &mehp::MEHPSlipLinkSolverConfig::oneOverSpringPartitionUpperLimit)
    .def_readwrite(
      "nr_of_crosslink_swaps_allowed_per_sliplink",
      &mehp::MEHPSlipLinkSolverConfig::nrOfCrosslinkSwapsAllowedPerSlipLink)
    .def_readwrite("slip_mode", &mehp::MEHPSlipLinkSolverConfig::slipMode)
    .def_readwrite("spring_breaking_length",
                   &mehp::MEHPSlipLinkSolverConfig::springBreakingLength)
    .def_readwrite("method", &mehp::MEHPSlipLinkSolverConfig::method)
    .def_readwrite("non_convergence_behaviour",
                   &mehp::MEHPSlipLinkSolverConfig::nonConvergenceBehaviour)
    .def("__repr__",
         [](const mehp::MEHPSlipLinkSolverConfig& c) -> std::string {
           std::ostringstream oss;
           oss << "MEHPSlipLinkSolverConfig(max_nr_of_steps=" << c.maxNrOfSteps
               << ", xtol=" << c.xtol
               << ", link_swapping_mode=" << enumRepr(c.linkSwappingMode)
               << ", slip_mode=" << enumRepr(c.slipMode)
               << ", method=" << enumRepr(c.method)
               << ", non_convergence_behaviour="
               << enumRepr(c.nonConvergenceBehaviour) << ")";
           return oss.str();
         })
    .def(py::pickle(
      [](const mehp::MEHPSlipLinkSolverConfig& c) {
        return py::make_tuple(c.maxNrOfSteps,
                              c.xtol,
                              c.initialResidualToUse,
                              c.simplificationMode,
                              c.inactiveRemovalCutoff,
                              c.doInnerIterations,
                              c.linkSwappingMode,
                              c.swappingFrequency,
                              c.oneOverSpringPartitionUpperLimit,
                              c.nrOfCrosslinkSwapsAllowedPerSlipLink,
                              c.slipMode,
                              c.springBreakingLength,
                              c.method,
                              c.nonConvergenceBehaviour);
      },
      [](const py::tuple& t) {
        if (t.size() != 14) {
          throw std::invalid_argument(
            "Invalid pickle state for MEHPSlipLinkSolverConfig.");
        }
        return mehp::MEHPSlipLinkSolverConfig{
          t[0].cast<long int>(),
          t[1].cast<double>(),
          t[2].cast<double>(),
          t[3].cast<mehp::StructureSimplificationMode>(),
          t[4].cast<double>(),
          t[5].cast<bool>(),
          t[6].cast<mehp::LinkSwappingMode>(),
          t[7].cast<int>(),
          t[8].cast<double>(),
          t[9].cast<int>(),
          t[10].cast<mehp::SlipMode>(),
          t[11].cast<double>(),
          t[12].cast<mehp::SlipLinkRelaxationMethod>(),
          t[13].cast<mehp::NonConvergenceBehaviour>()
        };
      }));

  py::class_<mehp::MEHPNonlinearSolverConfig, py::smart_holder>(
    m,
    "MEHPNonlinearSolverConfig",
    "Configuration for general nonlinear optimization MEHP equilibrium solving "
    "(matrix-free Newton-CG, the default, or NLopt).")
    .def(
      py::init([](const mehp::NonlinearSolverAlgorithm algorithm,
                  const long int maxNrOfSteps,
                  const double xtol,
                  const double ftol,
                  const mehp::StructureSimplificationMode simplificationMode,
                  const double inactiveRemovalCutoff,
                  const double springBreakingLength,
                  const mehp::SlipMode slipMode,
                  const double maxRelativeResidual,
                  const mehp::NonConvergenceBehaviour nonConvergenceBehaviour) {
        return mehp::MEHPNonlinearSolverConfig{ algorithm,
                                                maxNrOfSteps,
                                                xtol,
                                                ftol,
                                                simplificationMode,
                                                inactiveRemovalCutoff,
                                                springBreakingLength,
                                                slipMode,
                                                maxRelativeResidual,
                                                nonConvergenceBehaviour };
      }),
      py::arg_v("algorithm",
                mehp::NonlinearSolverAlgorithm::NEWTON_CG,
                "NonlinearSolverAlgorithm.NEWTON_CG"),
      py::arg("max_nr_of_steps") = 250000,
      py::kw_only(),
      py::arg("xtol") = 1e-12,
      py::arg("ftol") = 1e-9,
      py::arg_v("simplification_mode",
                mehp::StructureSimplificationMode::NO_SIMPLIFICATION,
                "StructureSimplificationMode.NO_SIMPLIFICATION"),
      py::arg("inactive_removal_cutoff") = 1e-6,
      py::arg("spring_breaking_length") = -1.0,
      py::arg_v("slip_mode", mehp::SlipMode::FIXED, "SlipMode.FIXED"),
      py::arg("max_relative_residual") = 1e-3,
      py::arg_v("non_convergence_behaviour",
                mehp::NonConvergenceBehaviour::THROW,
                "NonConvergenceBehaviour.THROW"))
    .def_readwrite("algorithm", &mehp::MEHPNonlinearSolverConfig::algorithm)
    .def_readwrite("max_nr_of_steps",
                   &mehp::MEHPNonlinearSolverConfig::maxNrOfSteps)
    .def_readwrite("xtol", &mehp::MEHPNonlinearSolverConfig::xtol)
    .def_readwrite("ftol", &mehp::MEHPNonlinearSolverConfig::ftol)
    .def_readwrite("simplification_mode",
                   &mehp::MEHPNonlinearSolverConfig::simplificationMode)
    .def_readwrite("inactive_removal_cutoff",
                   &mehp::MEHPNonlinearSolverConfig::inactiveRemovalCutoff)
    .def_readwrite("spring_breaking_length",
                   &mehp::MEHPNonlinearSolverConfig::springBreakingLength)
    .def_readwrite("slip_mode", &mehp::MEHPNonlinearSolverConfig::slipMode)
    .def_readwrite("max_relative_residual",
                   &mehp::MEHPNonlinearSolverConfig::maxRelativeResidual)
    .def_readwrite("non_convergence_behaviour",
                   &mehp::MEHPNonlinearSolverConfig::nonConvergenceBehaviour)
    .def(
      "__repr__",
      [](const mehp::MEHPNonlinearSolverConfig& c) -> std::string {
        std::ostringstream oss;
        oss << "MEHPNonlinearSolverConfig(algorithm=NonlinearSolverAlgorithm."
            << mehp::nonlinearSolverAlgorithmToString(c.algorithm)
            << ", max_nr_of_steps=" << c.maxNrOfSteps << ", xtol=" << c.xtol
            << ", ftol=" << c.ftol << ", slip_mode=" << enumRepr(c.slipMode)
            << ", non_convergence_behaviour="
            << enumRepr(c.nonConvergenceBehaviour) << ")";
        return oss.str();
      })
    .def(py::pickle(
      [](const mehp::MEHPNonlinearSolverConfig& c) {
        return py::make_tuple(c.algorithm,
                              c.maxNrOfSteps,
                              c.xtol,
                              c.ftol,
                              c.simplificationMode,
                              c.inactiveRemovalCutoff,
                              c.springBreakingLength,
                              c.slipMode,
                              c.maxRelativeResidual,
                              c.nonConvergenceBehaviour);
      },
      [](const py::tuple& t) {
        if (t.size() != 10) {
          throw std::invalid_argument(
            "Invalid pickle state for MEHPNonlinearSolverConfig.");
        }
        return mehp::MEHPNonlinearSolverConfig{
          t[0].cast<mehp::NonlinearSolverAlgorithm>(),
          t[1].cast<long int>(),
          t[2].cast<double>(),
          t[3].cast<double>(),
          t[4].cast<mehp::StructureSimplificationMode>(),
          t[5].cast<double>(),
          t[6].cast<double>(),
          t[7].cast<mehp::SlipMode>(),
          t[8].cast<double>(),
          t[9].cast<mehp::NonConvergenceBehaviour>()
        };
      }));

  py::class_<mehp::MEHPSolveResult, py::smart_holder>(
    m,
    "MEHPSolveResult",
    "Diagnostic summary returned by an MEHPSolver execution.")
    .def(py::init<>())
    .def_readonly("exit_reason", &mehp::MEHPSolveResult::exitReason)
    .def_readonly("nr_of_iterations", &mehp::MEHPSolveResult::nrOfIterations)
    .def_readonly("residual", &mehp::MEHPSolveResult::residual)
    .def_readonly("energy", &mehp::MEHPSolveResult::energy)
    .def_readonly("cg_fallback_triggered",
                  &mehp::MEHPSolveResult::cgFallbackTriggered)
    .def_readonly("effective_sle_solver",
                  &mehp::MEHPSolveResult::effectiveSLESolver)
    .def_readonly("nr_of_relocations", &mehp::MEHPSolveResult::nrOfRelocations)
    .def_readonly("nr_of_shifts", &mehp::MEHPSolveResult::nrOfShifts)
    .def_readonly("one_over_spring_partition_upper_limit_used",
                  &mehp::MEHPSolveResult::oneOverSpringPartitionUpperLimitUsed)
    .def("__repr__",
         [](const mehp::MEHPSolveResult& r) -> std::string {
           std::ostringstream oss;
           oss << "MEHPSolveResult(exit_reason=" << enumRepr(r.exitReason)
               << ", nr_of_iterations=" << r.nrOfIterations
               << ", residual=" << r.residual << ", energy=" << r.energy
               << ", effective_sle_solver=" << enumRepr(r.effectiveSLESolver)
               << ")";
           return oss.str();
         })
    .def(py::pickle(
      [](const mehp::MEHPSolveResult& r) {
        return py::make_tuple(r.exitReason,
                              r.nrOfIterations,
                              r.residual,
                              r.energy,
                              r.cgFallbackTriggered,
                              r.effectiveSLESolver,
                              r.nrOfRelocations,
                              r.nrOfShifts,
                              r.oneOverSpringPartitionUpperLimitUsed);
      },
      [](const py::tuple& t) {
        if (t.size() != 9) {
          throw std::invalid_argument(
            "Invalid pickle state for MEHPSolveResult.");
        }
        mehp::MEHPSolveResult r;
        r.exitReason = t[0].cast<mehp::ExitReason>();
        r.nrOfIterations = t[1].cast<size_t>();
        r.residual = t[2].cast<double>();
        r.energy = t[3].cast<double>();
        r.cgFallbackTriggered = t[4].cast<bool>();
        r.effectiveSLESolver = t[5].cast<mehp::SLESolver>();
        r.nrOfRelocations = t[6].cast<int>();
        r.nrOfShifts = t[7].cast<int>();
        r.oneOverSpringPartitionUpperLimitUsed = t[8].cast<double>();
        return r;
      }));

  py::class_<mehp::MEHPSolver, py::smart_holder>(
    m,
    "MEHPSolver",
    "Abstract strategy interface for solving mechanical equilibrium on an "
    "MEHPNetwork.")
    .def(
      "solve",
      &solveWithPythonDisplacements,
      (std::string("Solve for equilibrium link displacements on net starting "
                   "from u.") +
       IN_PLACE_U_DOC)
        .c_str(),
      py::arg("net"),
      py::arg("u").noconvert(),
      py::arg("force_evaluator"),
      py::arg("is_2d") = false);

  py::class_<mehp::LinearSystemMEHPSolver, mehp::MEHPSolver, py::smart_holder>(
    m,
    "LinearSystemMEHPSolver",
    "Equilibrium solver for linear (Hookean) MEHP networks via sparse linear "
    "system assembly.")
    .def(py::init<const mehp::MEHPLinearSolverConfig&>(),
         py::arg_v("config",
                   mehp::MEHPLinearSolverConfig{},
                   "MEHPLinearSolverConfig()"))
    .def_property("config",
                  &mehp::LinearSystemMEHPSolver::getConfig,
                  &mehp::LinearSystemMEHPSolver::setConfig)
    .def("get_config", &mehp::LinearSystemMEHPSolver::getConfig)
    .def(
      "set_config", &mehp::LinearSystemMEHPSolver::setConfig, py::arg("config"))
    .def("__repr__", &solverRepr);

  py::
    class_<mehp::SlipLinkRelaxationSolver, mehp::MEHPSolver, py::smart_holder>(
      m,
      "SlipLinkRelaxationSolver",
      "Iterative alternating coordinate and contour-partition relaxation "
      "solver for slip-link networks.")
      .def(py::init<const mehp::MEHPSlipLinkSolverConfig&>(),
           py::arg_v("config",
                     mehp::MEHPSlipLinkSolverConfig{},
                     "MEHPSlipLinkSolverConfig()"))
      .def_property("config",
                    &mehp::SlipLinkRelaxationSolver::getConfig,
                    &mehp::SlipLinkRelaxationSolver::setConfig)
      .def("get_config", &mehp::SlipLinkRelaxationSolver::getConfig)
      .def("set_config",
           &mehp::SlipLinkRelaxationSolver::setConfig,
           py::arg("config"))
      .def("__repr__", &solverRepr);

  py::class_<mehp::NonlinearOptimizationSolver,
             mehp::MEHPSolver,
             py::smart_holder>(m,
                               "NonlinearOptimizationSolver",
                               "General nonlinear energy minimization solver "
                               "for MEHP networks using Newton-CG or NLopt.")
    .def(py::init<const mehp::MEHPNonlinearSolverConfig&>(),
         py::arg_v("config",
                   mehp::MEHPNonlinearSolverConfig{},
                   "MEHPNonlinearSolverConfig()"))
    .def_property("config",
                  &mehp::NonlinearOptimizationSolver::getConfig,
                  &mehp::NonlinearOptimizationSolver::setConfig)
    .def("get_config", &mehp::NonlinearOptimizationSolver::getConfig)
    .def("set_config",
         &mehp::NonlinearOptimizationSolver::setConfig,
         py::arg("config"))
    .def("__repr__", &solverRepr);

  ////////////////////////////////////////////////////////////////
  // MARK: Unified MEHP Simulator
  py::class_<mehp::MEHPSimulator, py::smart_holder> mehpSimulatorClass(
    m,
    "MEHPSimulator",
    R"pbdoc(
      Unified Mechanical Equilibrium of Heterogeneous Polymers (MEHP) simulator
      coordinating a canonical MEHPNetwork, a stateless MEHPForceEvaluator,
      and an interchangeable MEHPSolver strategy.
    )pbdoc");

  mehpSimulatorClass
    .def(py::init([](const mehp::MEHPNetwork& network,
                     std::optional<std::shared_ptr<mehp::MEHPForceEvaluator>>
                       forceEvaluator,
                     const bool is2D,
                     const int crossLinkerType) {
           return mehp::MEHPSimulator(
             network,
             std::move(forceEvaluator).value_or(nullptr),
             is2D,
             crossLinkerType);
         }),
         ReleaseGil(),
         "Instantiate MEHPSimulator from an existing MEHPNetwork.",
         py::arg("network"),
         py::arg("force_evaluator") = std::nullopt,
         py::kw_only(),
         py::arg("is_2d") = false,
         py::arg("crosslinker_type") = 2)
    .def(py::init([](const pe::Universe& universe,
                     const pylimer_tools::topo::entanglement_detection::
                       AtomPairEntanglements& entanglements,
                     const int crossLinkerType,
                     const mehp::EntanglementMode entanglementMode,
                     std::optional<std::shared_ptr<mehp::MEHPForceEvaluator>>
                       forceEvaluator,
                     const bool is2D,
                     const bool keep2FunctionalCrosslinkers,
                     const bool removePrimaryLoops,
                     const bool assumeBoxLargeEnough) {
           return mehp::MEHPSimulator(
             universe,
             entanglements,
             crossLinkerType,
             entanglementMode,
             std::move(forceEvaluator).value_or(nullptr),
             is2D,
             keep2FunctionalCrosslinkers,
             removePrimaryLoops,
             assumeBoxLargeEnough);
         }),
         ReleaseGil(),
         "Instantiate MEHPSimulator from an atomistic Universe.",
         py::arg("universe"),
         py::arg_v(
           "entanglements",
           pylimer_tools::topo::entanglement_detection::AtomPairEntanglements(),
           "AtomPairEntanglements()"),
         py::arg("crosslinker_type") = 2,
         py::arg_v("entanglement_mode",
                   mehp::EntanglementMode::MERGED_LINKS,
                   "EntanglementMode.MERGED_LINKS"),
         py::arg("force_evaluator") = std::nullopt,
         py::kw_only(),
         py::arg("is_2d") = false,
         py::arg("keep_2functional_crosslinkers") = false,
         py::arg("remove_primary_loops") = false,
         py::arg("assume_box_large_enough") = false)
    .def(
      py::init([](const pe::Box& box,
                  const mehp::CrosslinkerUniverse& crosslinkerUniverse,
                  const pylimer_tools::topo::entanglement_detection::
                    StrandPairEntanglements& entanglements,
                  const int crossLinkerType,
                  const mehp::EntanglementMode entanglementMode,
                  std::optional<std::shared_ptr<mehp::MEHPForceEvaluator>>
                    forceEvaluator,
                  const bool is2D,
                  const bool removeDanglingChains,
                  const bool includeFreeChains,
                  const bool removePrimaryLoops,
                  const bool assumeBoxLargeEnough) {
        return mehp::MEHPSimulator(box,
                                   crosslinkerUniverse,
                                   entanglements,
                                   crossLinkerType,
                                   entanglementMode,
                                   std::move(forceEvaluator).value_or(nullptr),
                                   is2D,
                                   removeDanglingChains,
                                   includeFreeChains,
                                   removePrimaryLoops,
                                   assumeBoxLargeEnough);
      }),
      ReleaseGil(),
      "Instantiate MEHPSimulator from a Box and a CrosslinkerUniverse.",
      py::arg("box"),
      py::arg("crosslinker_universe"),
      py::arg_v(
        "entanglements",
        pylimer_tools::topo::entanglement_detection::StrandPairEntanglements(),
        "StrandPairEntanglements()"),
      py::arg("crosslinker_type") = 2,
      py::arg_v("entanglement_mode",
                mehp::EntanglementMode::MERGED_LINKS,
                "EntanglementMode.MERGED_LINKS"),
      py::arg("force_evaluator") = std::nullopt,
      py::kw_only(),
      py::arg("is_2d") = false,
      py::arg("remove_dangling_chains") = false,
      py::arg("include_free_chains") = false,
      py::arg("remove_primary_loops") = false,
      py::arg("assume_box_large_enough") = false)
    .def_static(
      "construct_with_random_entanglements",
      [](
        const pe::Universe& universe,
        const size_t nrOfEntanglementsToSample,
        const double upperSamplingCutoff,
        const double lowerSamplingCutoff,
        const size_t minNrOfEntanglements,
        const double sameStrandCutoff,
        const std::string& seed,
        const int crossLinkerType,
        const mehp::EntanglementMode entanglementMode,
        const bool ignoreCrosslinks,
        const pylimer_tools::topo::entanglement_detection::
          EntanglementFilteringMode filteringMode,
        std::optional<std::shared_ptr<mehp::MEHPForceEvaluator>> forceEvaluator,
        const bool is2D,
        const bool keep2FunctionalCrosslinkers,
        const bool removePrimaryLoops,
        const bool assumeBoxLargeEnough) -> mehp::MEHPSimulator {
        return mehp::MEHPSimulator::constructWithRandomEntanglements(
          universe,
          nrOfEntanglementsToSample,
          upperSamplingCutoff,
          lowerSamplingCutoff,
          minNrOfEntanglements,
          sameStrandCutoff,
          seed,
          crossLinkerType,
          entanglementMode,
          ignoreCrosslinks,
          filteringMode,
          std::move(forceEvaluator).value_or(nullptr),
          is2D,
          keep2FunctionalCrosslinkers,
          removePrimaryLoops,
          assumeBoxLargeEnough);
      },
      ReleaseGil(),
      "Construct MEHPSimulator from a Universe with randomly sampled "
      "entanglements.",
      py::arg("universe"),
      py::arg("nr_of_entanglements_to_sample"),
      py::arg("upper_sampling_cutoff"),
      py::kw_only(),
      py::arg("lower_sampling_cutoff") = 0.0,
      py::arg("min_nr_of_entanglements") = 0,
      py::arg("same_strand_cutoff") = mehp::DEFAULT_SAME_STRAND_CUTOFF,
      py::arg("seed") = "",
      py::arg("crosslinker_type") = 2,
      py::arg_v("entanglement_mode",
                mehp::EntanglementMode::MERGED_LINKS,
                "EntanglementMode.MERGED_LINKS"),
      py::arg("ignore_crosslinks") = true,
      py::arg_v("filtering_mode",
                pylimer_tools::topo::entanglement_detection::
                  EntanglementFilteringMode::NONE,
                "EntanglementFilteringMode.NONE"),
      py::arg("force_evaluator") = std::nullopt,
      py::arg("is_2d") = false,
      py::arg("keep_2functional_crosslinkers") = false,
      py::arg("remove_primary_loops") = false,
      py::arg("assume_box_large_enough") = false)
    .def(
      "__copy__",
      [](const mehp::MEHPSimulator& self) { return mehp::MEHPSimulator(self); },
      "Create a deep copy of this MEHPSimulator.")
    // Configuration & Mutators
    .def_property("force_evaluator",
                  &mehp::MEHPSimulator::getForceEvaluator,
                  &mehp::MEHPSimulator::setForceEvaluator,
                  "Active constitutive force evaluator.")
    .def("set_force_evaluator",
         &mehp::MEHPSimulator::setForceEvaluator,
         "Replace the constitutive force evaluator.",
         py::arg("force_evaluator"))
    .def("get_force_evaluator",
         &mehp::MEHPSimulator::getForceEvaluator,
         "Return the active constitutive force evaluator.")
    .def("config_mean_bond_length",
         &mehp::MEHPSimulator::configMeanBondLength,
         "Set the default bond length b0 (> 0) and update default_r02 = b0^2.",
         py::arg("mean_bond_length"))
    .def("config_mean_squared_bond_length",
         &mehp::MEHPSimulator::configMeanSquaredBondLength,
         "Set the default mean-squared bond length r02 (> 0) and update "
         "default_bond_length.",
         py::arg("r02"))
    .def("config_assume_box_large_enough",
         &mehp::MEHPSimulator::configAssumeBoxLargeEnough,
         R"pbdoc(
          Configure minimum-image PBC evaluation (``assume_box_large_enough``).

          .. warning::
             Calling this method with no arguments defaults ``assume=True``
             (the opposite of constructors, which default to
             ``assume_box_large_enough=False``). When ``assume=True``,
             minimum-image PBC is applied directly to endpoint coordinate
             differences on every evaluation; any strand exceeding half the
             box length (:math:`L / 2`) flips direction across the boundary,
             causing box-spanning strands and PBC-wrapping self-loops to
             silently collapse.
         )pbdoc",
         py::arg("assume") = true)
    .def("config_assume_network_is_complete",
         &mehp::MEHPSimulator::configAssumeNetworkIsComplete,
         "Configure whether the network represents the complete polymer "
         "system.",
         py::arg("assume") = true)
    .def_property("is_2d",
                  &mehp::MEHPSimulator::getIs2D,
                  &mehp::MEHPSimulator::setIs2D,
                  "Whether the simulator operates in 2D mode.")
    .def("set_is_2d",
         &mehp::MEHPSimulator::setIs2D,
         "Enable or disable 2D mode (zeros z-coordinates and displacements "
         "when enabled).",
         py::arg("is_2d"))
    .def("get_is_2d",
         &mehp::MEHPSimulator::getIs2D,
         "Return whether the simulator operates in 2D mode.")
    .def("deform_to",
         &mehp::MEHPSimulator::deformTo,
         ReleaseGil(),
         "Affinely deform the network and current displacements to target_box.",
         py::arg("target_box"))
    // Simplification
    .def("break_too_long_strands",
         &mehp::MEHPSimulator::breakTooLongStrands,
         ReleaseGil(),
         "Break and remove strands exceeding breaking_length.",
         py::arg("breaking_length"))
    .def("remove_inactive_links",
         &mehp::MEHPSimulator::removeInactiveLinks,
         ReleaseGil(),
         "Remove inactive springs, unlink bifunctional links, and prune "
         "zero-functional links.",
         py::arg("tolerance") = 1e-6)
    .def("unlink_bifunctional_links",
         &mehp::MEHPSimulator::unlinkBifunctionalLinks,
         ReleaseGil(),
         "Merge consecutive springs passing through bifunctional links.",
         py::arg("entanglements_only") = false)
    .def("simplify_network",
         &mehp::MEHPSimulator::simplifyNetwork,
         ReleaseGil(),
         "Run iterative topology simplification until convergence.",
         py::arg("mode"),
         py::arg("tolerance") = 1e-6,
         py::arg("breaking_length") = -1.0)
    // Unified Solver Execution
    .def(
      "run",
      [](mehp::MEHPSimulator& self) {
        return self.run(makePythonInterruptCallbacks());
      },
      ReleaseGil(),
      "Auto-select and run the default linear or nonlinear solver.")
    .def(
      "run",
      [](mehp::MEHPSimulator& self, const mehp::MEHPSolver& solver) {
        return self.run(solver, makePythonInterruptCallbacks());
      },
      ReleaseGil(),
      "Execute mechanical equilibrium solving using the provided MEHPSolver.",
      py::arg("solver"))
    .def(
      "run",
      [](mehp::MEHPSimulator& self,
         const mehp::MEHPLinearSolverConfig& config) {
        return self.run(config, makePythonInterruptCallbacks());
      },
      ReleaseGil(),
      "Execute LinearSystemMEHPSolver with the given configuration.",
      py::arg("config"))
    .def(
      "run",
      [](mehp::MEHPSimulator& self,
         const mehp::MEHPSlipLinkSolverConfig& config) {
        return self.run(config, makePythonInterruptCallbacks());
      },
      ReleaseGil(),
      "Execute SlipLinkRelaxationSolver with the given configuration.",
      py::arg("config"))
    .def(
      "run",
      [](mehp::MEHPSimulator& self,
         const mehp::MEHPNonlinearSolverConfig& config) {
        return self.run(config, makePythonInterruptCallbacks());
      },
      ReleaseGil(),
      "Execute NonlinearOptimizationSolver with the given configuration.",
      py::arg("config"))
    // Network & Diagnostic Getters
    .def_property_readonly("network",
                           &mehp::MEHPSimulator::getNetwork,
                           py::return_value_policy::copy,
                           "Copy of the underlying canonical MEHPNetwork.")
    .def("get_network",
         &mehp::MEHPSimulator::getNetwork,
         py::return_value_policy::copy,
         "Return a copy of the underlying MEHPNetwork.")
    .def("get_current_displacements",
         &mehp::MEHPSimulator::getCurrentDisplacements,
         "Return the current link displacement vector (size 3 * nr_of_links).")
    .def("set_current_displacements",
         &mehp::MEHPSimulator::setCurrentDisplacements,
         "Replace the current link displacement vector.",
         py::arg("new_displacements"))
    .def("get_initial_coordinates",
         &mehp::MEHPSimulator::getInitialCoordinates,
         "Return the initial link coordinates vector (size 3 * nr_of_links).")
    .def("get_spring_vectors",
         &mehp::MEHPSimulator::getSpringVectors,
         "Evaluate flattened spring end-to-end vectors (size 3 * "
         "nr_of_springs).")
    .def("get_spring_lengths",
         &mehp::MEHPSimulator::getSpringLengths,
         "Evaluate Euclidean lengths of all springs.")
    .def("get_average_spring_length",
         &mehp::MEHPSimulator::getAverageSpringLength,
         "Return the mean Euclidean spring length.")
    .def("get_spring_contour_length",
         &mehp::MEHPSimulator::getSpringContourLength,
         "Return per-spring contour lengths.")
    .def("get_spring_partitions",
         &mehp::MEHPSimulator::getSpringPartitions,
         "Return per-spring contour partitions.")
    .def("get_strand_contour_length",
         &mehp::MEHPSimulator::getStrandContourLength,
         "Return per-strand total contour lengths.")
    .def("get_average_contour_length",
         &mehp::MEHPSimulator::getAverageContourLength,
         "Return the mean spring contour length.")
    .def("get_nr_of_links",
         &mehp::MEHPSimulator::getNrOfLinks,
         "Return total number of links (nodes plus interior entanglements).")
    .def("get_nr_of_nodes",
         &mehp::MEHPSimulator::getNrOfNodes,
         "Return number of non-entanglement nodes.")
    .def("get_nr_of_strands",
         &mehp::MEHPSimulator::getNrOfStrands,
         "Return number of polymer and coupling strands.")
    .def("get_nr_of_springs",
         &mehp::MEHPSimulator::getNrOfSprings,
         "Return number of constitutive springs.")
    .def("get_nr_of_active_nodes",
         &mehp::MEHPSimulator::getNrOfActiveNodes,
         "Count elastically active non-entanglement nodes.",
         py::arg("tolerance") = 1e-3)
    .def("get_nr_of_active_springs",
         &mehp::MEHPSimulator::getNrOfActiveSprings,
         "Count elastically active springs.",
         py::arg("tolerance") = 1e-3)
    .def("get_nr_of_active_strands",
         &mehp::MEHPSimulator::getNrOfActiveStrands,
         "Count elastically active strands.",
         py::arg("tolerance") = 1e-3)
    .def("get_crosslinker_universe",
         &mehp::MEHPSimulator::getCrosslinkerVerse,
         "Reconstruct a coarse-grained Universe of crosslinker nodes.",
         ReleaseGil())
    .def("get_crosslinker_verse",
         &mehp::MEHPSimulator::getCrosslinkerVerse,
         "Alias for get_crosslinker_universe.",
         ReleaseGil())
    .def("get_default_r0_square",
         &mehp::MEHPSimulator::getDefaultR0Square,
         "Return the default mean-squared bond length b0^2.")
    .def("get_default_bond_length",
         &mehp::MEHPSimulator::getDefaultBondLength,
         "Return the default bond length b0.")
    .def("validate_network",
         &mehp::MEHPSimulator::validateNetwork,
         "Validate network dimensions, index mappings, and invariants.")
    .def_property_readonly("last_solve_result",
                           &mehp::MEHPSimulator::getLastSolveResult,
                           py::return_value_policy::copy,
                           "Diagnostic summary from the most recent solve.")
    .def("get_last_solve_result",
         &mehp::MEHPSimulator::getLastSolveResult,
         "Return diagnostic summary from the most recent solve.")
    .def("get_exit_reason",
         &mehp::MEHPSimulator::getExitReason,
         "Return the exit reason from the most recent solve.")
    .def("get_nr_of_iterations",
         &mehp::MEHPSimulator::getNrOfIterations,
         "Return iteration count from the most recent solve.")
    .def("get_simulation_has_run",
         &mehp::MEHPSimulator::getSimulationHasRun,
         "Return whether at least one solver run has completed.")
    // Physical & Topological Observables
    .def("get_energy",
         &mehp::MEHPSimulator::getEnergy,
         "Evaluate total network elastic energy (applies solver partition "
         "clamp for HookeanForceEvaluator).")
    .def("get_residuals",
         &mehp::MEHPSimulator::getResiduals,
         "Evaluate nodal force residuals (applies solver partition clamp for "
         "HookeanForceEvaluator).")
    .def("get_residual_norm",
         &mehp::MEHPSimulator::getResidualNorm,
         "Evaluate Euclidean norm of nodal force residuals (applies solver "
         "partition clamp for HookeanForceEvaluator).")
    .def("get_pressure",
         &mehp::MEHPSimulator::getPressure,
         "Evaluate hydrostatic pressure trace(stress) / 3 (applies solver "
         "partition clamp for HookeanForceEvaluator).")
    .def("get_gamma_factors",
         &mehp::MEHPSimulator::getGammaFactors,
         R"pbdoc(
Compute the per-spring topological Gamma factors :math:`\Gamma_i = \mathbf{r}_i^2 / (N_i b_0^2)`.

Summing this vector (``np.sum(sim.get_gamma_factors(b02))``) gives the unnormalized total
needed to compute the shear modulus :math:`G = (k_B T / V) \sum_i \Gamma_i`.

:param b02: Mean-squared bond length :math:`b_0^2` (defaults to network bond length squared).
)pbdoc",
         py::arg("b02") = -1.0)
    .def("get_gamma_factors_in_dir",
         &mehp::MEHPSimulator::getGammaFactorsInDir,
         R"pbdoc(
Compute the per-spring directional Gamma factors :math:`\Gamma_{i,\alpha} = r_{i,\alpha}^2 / (N_i b_0^2)`.

:param dir: Cartesian axis (``Axis.X``, ``Axis.Y``, or ``Axis.Z``).
:param b02: Mean-squared bond length :math:`b_0^2` (defaults to network bond length squared).
)pbdoc",
         py::arg("dir"),
         py::arg("b02") = -1.0)
    .def("get_gamma_factor",
         &mehp::MEHPSimulator::getGammaFactor,
         R"pbdoc(
Compute the average topological Gamma factor ``sum(gamma_factors) / denom``.

:param b02: Mean-squared bond length :math:`b_0^2` (defaults to network bond length squared).
:param nr_of_chains: Denominator for averaging. When ``< 1`` (default ``-1``), divides by
                     ``network.nr_of_strands`` — note that in ``EntanglementMode.SPRING``,
                     ``nr_of_strands`` includes entanglement coupling springs, so comparing
                     ``MERGED_LINKS`` vs. ``SPRING`` with the default ``-1`` is not apples-to-apples.
                     Pass ``1`` or use ``np.sum(get_gamma_factors(b02))`` when computing shear modulus.
)pbdoc",
         py::arg("b02") = -1.0,
         py::arg("nr_of_chains") = -1)
    .def("get_soluble_weight_fraction",
         &mehp::MEHPSimulator::getSolubleWeightFraction,
         "Compute the soluble weight fraction.",
         py::arg("tolerance") = 1e-3)
    .def("get_dangling_weight_fraction",
         &mehp::MEHPSimulator::getDanglingWeightFraction,
         "Compute the dangling weight fraction.",
         py::arg("tolerance") = 1e-3)
    .def("get_active_weight_fraction",
         &mehp::MEHPSimulator::getActiveWeightFraction,
         "Compute the elastically active weight fraction.",
         py::arg("tolerance") = 1e-3)
    .def("get_effective_functionality_of_atoms",
         &mehp::MEHPSimulator::getEffectiveFunctionalityOfAtoms,
         "Compute effective active functionality keyed by original atom ID.",
         py::arg("tolerance") = 1e-3,
         ReleaseGil())
    .def("count_active_clustered_atoms",
         &mehp::MEHPSimulator::countActiveClusteredAtoms,
         "Count total atoms in clusters connected to at least one active "
         "strand.",
         py::arg("tolerance") = 1e-3,
         ReleaseGil())
    .def("get_indices_of_active_nodes",
         &mehp::MEHPSimulator::getIndicesOfActiveNodes,
         "Return link indices of active non-entanglement nodes.",
         py::arg("tolerance") = 1e-3)
    .def("get_num_intra_chain_slip_links",
         &mehp::MEHPSimulator::getNumIntraChainSlipLinks,
         "Count interior entanglement links appearing multiple times on a "
         "single strand.")
    .def("get_num_intra_chain_sliplinks",
         &mehp::MEHPSimulator::getNumIntraChainSlipLinks,
         "Alias for get_num_intra_chain_slip_links.")
    .def("get_nr_of_intra_chain_sliplinks",
         &mehp::MEHPSimulator::getNumIntraChainSlipLinks,
         "Alias for get_num_intra_chain_slip_links.")
    // OutputSupportingSimulation methods & overrides
    .def("config_step_output",
         &mehp::MEHPSimulator::configStepOutput,
         "Configure per-step output columns and destinations.",
         py::arg("output_configuration"))
    .def("config_average_output",
         &mehp::MEHPSimulator::configAverageOutput,
         "Configure block-averaged output columns and destinations.",
         py::arg("values"))
    .def("config_auto_correlator_output",
         &mehp::MEHPSimulator::configAutoCorrelatorOutput,
         "Configure multi-tau autocorrelator outputs.",
         py::arg("values"),
         py::arg("num_corr_in") = 32,
         py::arg("p") = 16,
         py::arg("m") = 2)
    .def("config_restart_output",
         &mehp::MEHPSimulator::configRestartOutput,
         "Configure periodic restart file writing.",
         py::arg("file"),
         py::arg("output_every") = 50000)
    .def("has_outputs",
         &mehp::MEHPSimulator::hasOutputs,
         "Return whether any step, average, or correlator outputs are "
         "configured.")
    .def("get_current_time",
         &mehp::MEHPSimulator::getCurrentTime,
         "Return simulation time (current_step if >= 0, else iteration count).",
         py::arg("current_step") = 0.0)
    .def("get_temperature",
         &mehp::MEHPSimulator::getTemperature,
         "Return temperature (0.0 for static MEHP equilibrium).")
    .def("get_gamma",
         &mehp::MEHPSimulator::getGamma,
         "Return mean Gamma factor using the network's configured b0^2.")
    .def("get_timestep",
         &mehp::MEHPSimulator::getTimestep,
         "Return unit pseudo-timestep (1.0).")
    .def("get_volume",
         &mehp::MEHPSimulator::getVolume,
         "Return simulation box volume.")
    .def("get_residual",
         &mehp::MEHPSimulator::getResidual,
         "Return Euclidean norm of nodal force residuals.")
    .def("get_stress_tensor",
         &mehp::MEHPSimulator::getStressTensor,
         "Evaluate the 3x3 virial stress tensor (applies solver partition "
         "clamp for HookeanForceEvaluator).")
    .def("get_bond_lengths",
         &mehp::MEHPSimulator::getBondLengths,
         "Return Euclidean lengths of all springs.")
    .def("get_coordinates",
         &mehp::MEHPSimulator::getCoordinates,
         "Return current deformed link coordinates (initial + displacements).")
    .def("get_num_relocations",
         &mehp::MEHPSimulator::getNumRelocations,
         "Return number of crosslink branch hops from the last solve.")
    .def("get_num_shifts",
         &mehp::MEHPSimulator::getNumShifts,
         "Return number of slip-link shifts/swaps from the last solve.")
    .def("get_num_bonds_to_form",
         &mehp::MEHPSimulator::getNumBondsToForm,
         "Return number of pending bonds to form (always 0 for MEHP).")
    .def("get_nr_of_atoms",
         &mehp::MEHPSimulator::getNumAtoms,
         "Return number of non-entanglement nodes.")
    .def("get_nr_of_extra_atoms",
         &mehp::MEHPSimulator::getNumExtraAtoms,
         "Return number of interior entanglement links.")
    .def("get_nr_of_bonds",
         &mehp::MEHPSimulator::getNumBonds,
         "Return number of strands.")
    .def("get_nr_of_extra_bonds",
         &mehp::MEHPSimulator::getNumExtraBonds,
         "Return number of entanglement coupling springs.")
    .def("get_nr_of_particles",
         &mehp::MEHPSimulator::getNumParticles,
         "Return number of non-entanglement nodes.")
    .def("__repr__",
         [](const mehp::MEHPSimulator& sim) -> std::string {
           std::ostringstream oss;
           oss << "MEHPSimulator(nr_of_links=" << sim.getNrOfLinks()
               << ", nr_of_nodes=" << sim.getNrOfNodes()
               << ", nr_of_strands=" << sim.getNrOfStrands()
               << ", nr_of_springs=" << sim.getNrOfSprings()
               << ", is_2d=" << (sim.getIs2D() ? "True" : "False")
               << ", has_run=" << (sim.getSimulationHasRun() ? "True" : "False")
               << ")";
           return oss.str();
         })
#ifdef CEREALIZABLE
    .def("write_restart_file",
         &mehp::MEHPSimulator::writeRestartFile,
         "Serialize simulator state to a restart file.",
         py::arg("file"),
         ReleaseGil())
    .def_static("read_restart_file",
                &mehp::MEHPSimulator::readRestartFile,
                "Restore an MEHPSimulator from a restart file.",
                py::arg("file"),
                ReleaseGil())
    .def(
      "serialize_to_string",
      [](const mehp::MEHPSimulator& sim) {
        return py::bytes(sim.serializeToString());
      },
      "Serialize simulator state to a binary bytes buffer.")
    .def_static("construct_from_string",
                &mehp::MEHPSimulator::constructFromString,
                "Restore an MEHPSimulator from a serialized bytes buffer.",
                py::arg("s"))
    .def(py::pickle(
      [](const mehp::MEHPSimulator& sim) {
        return py::make_tuple(py::bytes(sim.serializeToString()));
      },
      [](const py::tuple& t) {
        if (t.size() != 1) {
          throw std::runtime_error("Invalid pickle state for MEHPSimulator.");
        }
        const std::string in = t[0].cast<std::string>();
        return mehp::MEHPSimulator::constructFromString(in);
      }))
#endif
    ;

  // Bind slip-link insertion with both underscore and legacy naming
  bindSlipLinkInsertionMethods(
    mehpSimulatorClass, "add_slip_links", "randomly_add_slip_links");
  bindSlipLinkInsertionMethods(
    mehpSimulatorClass, "add_sliplinks", "randomly_add_sliplinks");

  /**
   * DPD Simulations
   */

  ////////////////////////////////////////////////////////////////
  // MARK: DPD Simulator
  py::native_enum<dpd::DPDBackend>(
    m,
    "DPDBackend",
    "enum.Enum",
    "Compute backend for DPD force evaluation and time integration.")
    .value("CPU", dpd::DPDBackend::CPU, "OpenMP-parallel CPU backend.")
    .value("METAL",
           dpd::DPDBackend::METAL,
           "Apple Silicon Metal GPU backend (float32).")
    .value("AUTO",
           dpd::DPDBackend::AUTO,
           "Automatically select Metal GPU for systems with >= 1,000 atoms "
           "when available, otherwise CPU.")
    .finalize();

  py::native_enum<dpd::SlipSpringCollapseHandling>(
    m,
    "SlipSpringCollapseHandling",
    "enum.Enum",
    "How a slip-spring shift move that would place both slip-spring ends on "
    "the same bead is treated.")
    .value("RELOCATE_RANDOMLY",
           dpd::SlipSpringCollapseHandling::RELOCATE_RANDOMLY,
           "Re-create the slip-spring between a random eligible bead pair "
           "(Langeloth et al., 2013).")
    .value("REJECT",
           dpd::SlipSpringCollapseHandling::REJECT,
           "Reject the move (Schneider et al., 2021).")
    .finalize();

  py::native_enum<dpd::PairVirialContribution>(
    m,
    "PairVirialContribution",
    "enum.Enum",
    "Which DPD pair forces enter the virial stress tensor and pressure.")
    .value("ALL_PAIR_FORCES",
           dpd::PairVirialContribution::ALL_PAIR_FORCES,
           "Conservative, dissipative and random pair forces.")
    .value("CONSERVATIVE_ONLY",
           dpd::PairVirialContribution::CONSERVATIVE_ONLY,
           "Conservative pair forces only, as for the equation of state of "
           "Groot & Warren (1997). Bond and kinetic terms are kept.")
    .finalize();

  py::native_enum<dpd::SlipSpringRelocationAcceptance>(
    m,
    "SlipSpringRelocationAcceptance",
    "enum.Enum",
    "Acceptance rule of the slip-spring relocation move.")
    .value("METROPOLIS_HASTINGS",
           dpd::SlipSpringRelocationAcceptance::METROPOLIS_HASTINGS,
           "Correct for the different probabilities to propose the old and the "
           "new bead pair, i.e., obey detailed balance.")
    .value("METROPOLIS",
           dpd::SlipSpringRelocationAcceptance::METROPOLIS,
           "Use the energy difference only, as in the published procedures.")
    .finalize();

  py::native_enum<dpd::SlipSpringRedundancyHandling>(
    m,
    "SlipSpringRedundancyHandling",
    "enum.Enum",
    "Which slip-springs exert a force if several bonds connect the same two "
    "beads.")
    .value(
      "NO_FORCE",
      dpd::SlipSpringRedundancyHandling::NO_FORCE,
      "A slip-spring parallel to a covalent bond or to another slip-spring "
      "exerts no force (Schneider et al., 2021).")
    .value("FULL_FORCE",
           dpd::SlipSpringRedundancyHandling::FULL_FORCE,
           "Every slip-spring exerts its force (Langeloth et al., 2013; "
           "Masubuchi et al., 2016).")
    .finalize();

  py::native_enum<dpd::SlipSpringCrosslinkHandling>(
    m,
    "SlipSpringCrosslinkHandling",
    "enum.Enum",
    "Which beads of a network slip-springs stay away from, in addition to "
    "beads of the crosslinker type.")
    .value("EXCLUDE_BRANCH_POINTS",
           dpd::SlipSpringCrosslinkHandling::EXCLUDE_BRANCH_POINTS,
           "Beads with more than two covalent bonds.")
    .value("EXCLUDE_CROSSLINKED_BEADS",
           dpd::SlipSpringCrosslinkHandling::EXCLUDE_CROSSLINKED_BEADS,
           "Also both beads of each bond formed since the simulator was "
           "constructed. Slip-springs do not move along these bonds (Schneider "
           "et al., 2021).")
    .finalize();

  py::native_enum<dpd::SlipSpringEnsemble>(
    m,
    "SlipSpringEnsemble",
    "enum.Enum",
    "The ensemble and kinetics of the slip-springs.")
    .value("CANONICAL",
           dpd::SlipSpringEnsemble::CANONICAL,
           "Fixed number of slip-springs, moved by Metropolis relocation and "
           "shift sweeps (Langeloth et al., 2013).")
    .value(
      "GRAND_CANONICAL",
      dpd::SlipSpringEnsemble::GRAND_CANONICAL,
      "Fluctuating number of slip-springs at a given fugacity, with Glauber "
      "hops, and creation and destruction at the chain ends (Masubuchi et "
      "al., 2016).")
    .finalize();

  py::native_enum<dpd::DPDIntegrator>(
    m, "DPDIntegrator", "enum.Enum", "The time integration scheme.")
    .value(
      "GROOT_WARREN",
      dpd::DPDIntegrator::GROOT_WARREN,
      "Modified velocity-Verlet with the parameter lambda (Groot & Warren, "
      "1997).")
    .value(
      "DPD_VV",
      dpd::DPDIntegrator::DPD_VV,
      "Velocity-Verlet that re-evaluates the dissipative forces at the end "
      "of each step (Nikunen et al., 2007). CPU only.")
    .finalize();

  py::native_enum<dpd::RandomForceDistribution>(
    m,
    "RandomForceDistribution",
    "enum.Enum",
    "The distribution of the random pair forces, with zero mean and unit "
    "variance.")
    .value("UNIFORM",
           dpd::RandomForceDistribution::UNIFORM,
           "Uniform (Groot & Warren, 1997).")
    .value("GAUSSIAN",
           dpd::RandomForceDistribution::GAUSSIAN,
           "Gaussian (Nikunen et al., 2007). CPU only.")
    .finalize();

  py::native_enum<dpd::VerletSkinMode>(
    m,
    "VerletSkinMode",
    "enum.Enum",
    "How the Verlet neighbour-list skin distance is chosen.")
    .value(
      "AUTO", dpd::VerletSkinMode::AUTO, "Derive the skin from the time step.")
    .value("FIXED",
           dpd::VerletSkinMode::FIXED,
           "Use the skin passed to :meth:`DPDSimulator.config_verlet_skin`.")
    .finalize();

  py::class_<dpd::DPDSimulator, py::smart_holder>(m,
                                                  "DPDSimulator",
                                                  R"pbdoc(
     Dissipative particle dynamics (DPD, :cite:t:`groot_dissipative_1997`) with optional
     slip-springs as presented by :cite:t:`langeloth_recovering_2013`
     and :cite:t:`schneider_simulation_2021`.

     See :ref:`dpd_reference_procedures` for how to configure it for the procedures
     of these and other reference papers.
     )pbdoc")
    .def(py::init<const pe::Universe&,
                  const int,
                  const int,
                  const bool,
                  const std::string&,
                  const bool>(),
         ReleaseGil(),
         "Get an instance of this class",
         py::arg("universe"),
         py::arg("crosslinker_type") = 2,
         py::arg("slipspring_bond_type") = 9,
         py::kw_only(),
         py::arg("is_2d") = false,
         py::arg("seed") = "",
         py::arg("assume_box_large_enough") = false)
    .def(
      "run_simulation",
      [](dpd::DPDSimulator& sim,
         const long int nSteps,
         const std::optional<double> dt,
         const bool withMC) {
        if (dt.has_value()) {
          sim.configTimeStep(*dt);
        }
        const mehp::MEHPSolveCallbacks callbacks =
          makePythonInterruptCallbacks();
        const py::gil_scoped_release release;
        sim.runSimulation(nSteps,
                          withMC,
                          callbacks.shouldInterrupt,
                          callbacks.cleanupInterrupt);
      },
      R"pbdoc(
          Run the simulation for a number of steps.

          The run continues from the current state. Unless a box deformation is pending,
          splitting it into several calls does not change its result. The forces are re-evaluated first if
          force-field parameters changed since the last evaluation.

          Other Python threads can run in the meantime, but must not use this simulator.
          Signals, e.g. Ctrl+C, interrupt the run after the current step; the simulator
          is left in a valid state, from which the run can be continued.

          :param n_steps: Number of DPD time steps to do
          :param dt: Time step, as in :meth:`config_time_step` (``None``: keep the configured one)
          :param with_MC: Whether to do a Monte Carlo sequence of slip-spring moves every
              :meth:`config_num_steps_dpd` steps
     )pbdoc",
      py::arg("n_steps"),
      py::arg("dt") = py::none(),
      py::arg("with_MC") = false)
    .def("config_assume_box_large_enough",
         &dpd::DPDSimulator::configAssumeBoxLargeEnough,
         R"pbdoc(
          Configure whether to assume minimum-image PBC is sufficient for all bonds.

          .. warning::
             Calling this method with no arguments defaults ``assume=True``
             (the opposite of the constructor, which defaults to
             ``assume_box_large_enough=False``). When ``assume=True``,
             minimum-image PBC is applied directly on every bond evaluation;
             any bond or strand exceeding half the box length (:math:`L / 2`)
             flips direction across the boundary, causing box-spanning strands
             and PBC-wrapping self-loops to silently collapse. Keep ``False``
             so per-bond periodic box offsets are tracked unless all bonds are
             guaranteed shorter than :math:`L / 2`.
         )pbdoc",
         py::arg("assume") = true)
    .def("assumes_box_large_enough",
         &dpd::DPDSimulator::assumesBoxLargeEnough,
         R"pbdoc(
          Return ``True`` if minimum-image PBC is assumed sufficient for bonds, ``False`` if per-bond periodic box offsets are tracked.
         )pbdoc")
    .def("create_slip_springs",
         &dpd::DPDSimulator::createSlipSprings,
         ReleaseGil(),
         R"pbdoc(
          Randomly add up to the specified number of slip-springs to eligible neighbours within the configured cut-offs.

          :param num: Maximum number of slip-springs to create
          :param bond_type: Bond type for created slip-springs (``0`` inherits ``slipspring_bond_type``)
          :return: Number of slip-springs actually created
     )pbdoc",
         py::arg("num"),
         py::arg("bond_type") = 0)
    .def("shift_slip_springs",
         &dpd::DPDSimulator::shiftSlipSprings,
         ReleaseGil(),
         R"pbdoc(
          Perform one sweep of Monte Carlo slip-spring shift moves along polymer chains.

          :param kbt: Thermal energy scale :math:`k_B T` for Metropolis acceptance (must be ``>= 0``)
          :return: Number of accepted shift moves
     )pbdoc",
         py::arg("kbt") = 1.0)
    .def("relocate_slip_springs",
         &dpd::DPDSimulator::relocateSlipSprings,
         ReleaseGil(),
         R"pbdoc(
          Perform one sweep of Monte Carlo slip-spring chain-end relocation moves.

          :param kbt: Thermal energy scale :math:`k_B T` for Metropolis acceptance (must be ``>= 0``)
          :return: Number of accepted relocation moves
     )pbdoc",
         py::arg("kbt") = 1.0)
    .def("config_a",
         &dpd::DPDSimulator::configA,
         R"pbdoc(
          Configure the force-field (pair-style) parameter `A`.

          This is the repulsion between all atom-type pairs without an override
          from :meth:`config_pair_a`.
     )pbdoc",
         py::arg("A") = 25.)
    .def("get_a",
         &dpd::DPDSimulator::getA,
         R"pbdoc(
          Get the repulsion parameter `A` used for atom-type pairs without an override.
     )pbdoc")
    .def("config_pair_a",
         &dpd::DPDSimulator::configPairA,
         R"pbdoc(
          Configure the repulsion :math:`a_{ij}` between two atom types.

          The value is symmetric in the two types and overrides `A` for this pair,
          e.g. to map a Flory–Huggins parameter at :math:`\rho = 3` via
          :math:`a_{ij} \approx a_{ii} + 3.50 \chi_{ij}` for single beads, or
          :math:`a_{ij} \approx a_{ii} + 3.27 \chi_{ij}` for chains
          (:cite:t:`groot_dissipative_1997`).

          :param type_i: First atom type
          :param type_j: Second atom type
          :param a_ij: Repulsion strength between the two types
     )pbdoc",
         py::arg("type_i"),
         py::arg("type_j"),
         py::arg("a_ij"))
    .def("get_pair_a",
         &dpd::DPDSimulator::getPairA,
         R"pbdoc(
          Get the repulsion :math:`a_{ij}` between two atom types.
     )pbdoc",
         py::arg("type_i"),
         py::arg("type_j"))
    .def("clear_pair_a",
         &dpd::DPDSimulator::clearPairA,
         R"pbdoc(
          Remove all per-type repulsion overrides, so that `A` applies to all pairs again.
     )pbdoc")
    .def("config_bond_rest_length",
         &dpd::DPDSimulator::configBondRestLength,
         R"pbdoc(
          Configure the rest length :math:`r_0` of the covalent bond springs,
          :math:`U = \frac{k}{2} (|\mathbf{r}| - r_0)^2`.

          A finite rest length together with stiff bonds and a strong repulsion
          prevents chain crossing (:cite:t:`nikunen_reptational_2007`).
          Slip-springs always keep a zero rest length.

          :param rest_length: Rest length (``0`` by default)
     )pbdoc",
         py::arg("rest_length") = 0.)
    .def("get_bond_rest_length",
         &dpd::DPDSimulator::getBondRestLength,
         R"pbdoc(
          Get the rest length of the covalent bond springs.
     )pbdoc")
    .def("config_slip_spring_collapse_handling",
         &dpd::DPDSimulator::configSlipSpringCollapseHandling,
         R"pbdoc(
          Configure how a shift move that would place both ends of a slip-spring
          on the same bead is treated.

          :param handling: :attr:`SlipSpringCollapseHandling.RELOCATE_RANDOMLY` (default,
              :cite:t:`langeloth_recovering_2013`) or :attr:`SlipSpringCollapseHandling.REJECT`
              (:cite:t:`schneider_simulation_2021`)
     )pbdoc",
         py::arg("handling") =
           dpd::SlipSpringCollapseHandling::RELOCATE_RANDOMLY)
    .def("get_slip_spring_collapse_handling",
         &dpd::DPDSimulator::getSlipSpringCollapseHandling,
         R"pbdoc(
          Get how collapsing slip-spring shift moves are treated.
     )pbdoc")
    .def("config_slip_spring_relocation_acceptance",
         &dpd::DPDSimulator::configSlipSpringRelocationAcceptance,
         R"pbdoc(
          Configure the acceptance rule of the slip-spring relocation move.

          See :ref:`dpd_reference_procedures` for its derivation.

          :param acceptance: :attr:`SlipSpringRelocationAcceptance.METROPOLIS_HASTINGS` (default),
              or :attr:`SlipSpringRelocationAcceptance.METROPOLIS` to follow
              :cite:t:`langeloth_recovering_2013` and :cite:t:`schneider_simulation_2021` literally
     )pbdoc",
         py::arg("acceptance") =
           dpd::SlipSpringRelocationAcceptance::METROPOLIS_HASTINGS)
    .def("get_slip_spring_relocation_acceptance",
         &dpd::DPDSimulator::getSlipSpringRelocationAcceptance,
         R"pbdoc(
          Get the acceptance rule of the slip-spring relocation move.
     )pbdoc")
    .def("config_slip_spring_redundancy_handling",
         &dpd::DPDSimulator::configSlipSpringRedundancyHandling,
         R"pbdoc(
          Configure whether a slip-spring parallel to a covalent bond or to another
          slip-spring exerts a force.

          The Monte Carlo moves use the energy of the slip-spring in either case, i.e.,
          only with ``FULL_FORCE`` do beads and slip-springs sample the same energy.

          :param handling: :attr:`SlipSpringRedundancyHandling.NO_FORCE` (default,
              :cite:t:`schneider_simulation_2021`) or
              :attr:`SlipSpringRedundancyHandling.FULL_FORCE`
              (:cite:t:`langeloth_recovering_2013`, :cite:t:`masubuchi_multichain_2016`)
     )pbdoc",
         py::arg("handling") = dpd::SlipSpringRedundancyHandling::NO_FORCE)
    .def("get_slip_spring_redundancy_handling",
         &dpd::DPDSimulator::getSlipSpringRedundancyHandling,
         R"pbdoc(
          Get whether redundant slip-springs exert a force.
     )pbdoc")
    .def("config_slip_spring_crosslink_handling",
         &dpd::DPDSimulator::configSlipSpringCrosslinkHandling,
         R"pbdoc(
          Configure which beads of a network slip-springs stay away from.

          By default, these are beads of the crosslinker type and beads with more than two
          bonds. A chain end that was linked to another chain has two bonds only, i.e.,
          slip-springs may sit on it, and even pass to the other chain.
          ``EXCLUDE_CROSSLINKED_BEADS`` prevents both for all bonds formed since the
          simulator was constructed. A slip-spring that is on a bead when it is crosslinked
          can leave along the original chain, but not return.

          :param handling: :attr:`SlipSpringCrosslinkHandling.EXCLUDE_BRANCH_POINTS` (default)
              or :attr:`SlipSpringCrosslinkHandling.EXCLUDE_CROSSLINKED_BEADS`
              (:cite:t:`schneider_simulation_2021`)
     )pbdoc",
         py::arg("handling") =
           dpd::SlipSpringCrosslinkHandling::EXCLUDE_BRANCH_POINTS)
    .def("get_slip_spring_crosslink_handling",
         &dpd::DPDSimulator::getSlipSpringCrosslinkHandling,
         R"pbdoc(
          Get which beads of a network slip-springs stay away from.
     )pbdoc")
    .def("config_slip_spring_ensemble",
         &dpd::DPDSimulator::configSlipSpringEnsemble,
         R"pbdoc(
          Configure whether the number of slip-springs is fixed or fluctuates.

          In the grand-canonical ensemble (:cite:t:`masubuchi_multichain_2016`), an MC sequence of
          ``run_simulation(..., with_MC=True)`` consists of :meth:`config_num_steps_mc` steps of
          :meth:`run_slip_spring_kinetics`. Use ``config_num_steps_dpd(1)`` and
          ``config_num_steps_mc(1)`` for one step of the kinetics per DPD step.
          Slip-springs are created up to a length of :meth:`config_slipspring_high_cutoff`.
          The low cut-off and the options for relocation, shifts and collapse are not used.
          :meth:`get_num_shifts` then counts the hops, and :meth:`get_num_relocations` the
          created slip-springs of the last MC sequence.

          :param ensemble: :attr:`SlipSpringEnsemble.CANONICAL` (default) or
              :attr:`SlipSpringEnsemble.GRAND_CANONICAL`
     )pbdoc",
         py::arg("ensemble") = dpd::SlipSpringEnsemble::CANONICAL)
    .def("get_slip_spring_ensemble",
         &dpd::DPDSimulator::getSlipSpringEnsemble,
         R"pbdoc(
          Get whether the number of slip-springs is fixed or fluctuates.
     )pbdoc")
    .def("config_slip_spring_fugacity",
         &dpd::DPDSimulator::configSlipSpringFugacity,
         R"pbdoc(
          Configure the fugacity :math:`z = e^{\nu / k_B T}` of the slip-springs in the
          grand-canonical ensemble, with the chemical potential :math:`\nu`.

          The mean number of slip-springs is proportional to it, if their effect on the
          bead positions is negligible. The default ``0`` creates none.

          :param fugacity: The fugacity (must be ``>= 0``)
     )pbdoc",
         py::arg("fugacity"))
    .def("get_slip_spring_fugacity",
         &dpd::DPDSimulator::getSlipSpringFugacity,
         R"pbdoc(
          Get the fugacity of the slip-springs in the grand-canonical ensemble.
     )pbdoc")
    .def("config_slip_spring_hop_probability",
         &dpd::DPDSimulator::configSlipSpringHopProbability,
         R"pbdoc(
          Configure the mobility :math:`p_0 = k_B T \Delta t / (\zeta_s r_c^2)` of the
          slip-springs in the grand-canonical ensemble.

          Within one step of the kinetics, an end hops to a given neighbour with the probability
          :math:`p_0 (1 - \tanh(\Delta U / 2 k_B T))`, i.e., :math:`p_0` if the energy does not
          change. Creation and destruction at the chain ends scale with :math:`p_0`, too, so that
          it does not affect the equilibrium.

          :param probability: The probability :math:`p_0`, within ``(0, 0.25]``
     )pbdoc",
         py::arg("probability") = 0.06)
    .def("get_slip_spring_hop_probability",
         &dpd::DPDSimulator::getSlipSpringHopProbability,
         R"pbdoc(
          Get the mobility of the slip-springs in the grand-canonical ensemble.
     )pbdoc")
    .def("run_slip_spring_kinetics",
         &dpd::DPDSimulator::runSlipSpringKinetics,
         ReleaseGil(),
         R"pbdoc(
          Perform steps of the grand-canonical slip-spring kinetics at fixed bead positions:
          hops of all ends, then destruction, then creation of slip-springs at the chain ends.

          :param num_steps: Number of steps
          :param kbt: Thermal energy scale :math:`k_B T` (must be ``>= 0``)
          :return: Number of hops
     )pbdoc",
         py::arg("num_steps") = 1,
         py::arg("kbt") = 1.0)
    .def("config_integrator",
         &dpd::DPDSimulator::configIntegrator,
         R"pbdoc(
          Configure the time integration scheme.

          :attr:`DPDIntegrator.DPD_VV` updates positions and velocities like
          :attr:`DPDIntegrator.GROOT_WARREN` with :math:`\lambda = 1/2`, and then evaluates the
          dissipative forces again, with the new velocities. This costs a second pass over all
          pairs, without random numbers. :meth:`config_lambda` has no effect on it. It is not
          available on the Metal backend; :attr:`DPDBackend.AUTO` selects the CPU instead.

          :param integrator: :attr:`DPDIntegrator.GROOT_WARREN` (default) or
              :attr:`DPDIntegrator.DPD_VV` (:cite:t:`nikunen_reptational_2007`)
     )pbdoc",
         py::arg("integrator") = dpd::DPDIntegrator::GROOT_WARREN)
    .def("get_integrator",
         &dpd::DPDSimulator::getIntegrator,
         R"pbdoc(
          Get the time integration scheme.
     )pbdoc")
    .def("config_random_force_distribution",
         &dpd::DPDSimulator::configRandomForceDistribution,
         R"pbdoc(
          Configure the distribution of the random pair forces.

          Gaussian random numbers are not available on the Metal backend.

          :param distribution: :attr:`RandomForceDistribution.UNIFORM` (default,
              :cite:t:`groot_dissipative_1997`) or :attr:`RandomForceDistribution.GAUSSIAN`
              (:cite:t:`nikunen_reptational_2007`)
     )pbdoc",
         py::arg("distribution") = dpd::RandomForceDistribution::UNIFORM)
    .def("get_random_force_distribution",
         &dpd::DPDSimulator::getRandomForceDistribution,
         R"pbdoc(
          Get the distribution of the random pair forces.
     )pbdoc")
    .def("config_print_timings",
         &dpd::DPDSimulator::configPrintTimings,
         R"pbdoc(
          Configure whether :meth:`run_simulation` prints how much time was spent in
          each part of the simulation to the standard output (off by default).

          :param enable: Whether to print the timings
     )pbdoc",
         py::arg("enable") = true)
    .def("get_print_timings",
         &dpd::DPDSimulator::getPrintTimings,
         R"pbdoc(
          Get whether :meth:`run_simulation` prints timings.
     )pbdoc")
    .def("config_pair_virial_contribution",
         &dpd::DPDSimulator::configPairVirialContribution,
         R"pbdoc(
          Configure which pair forces enter the virial stress tensor and pressure.

          :param contribution: :attr:`PairVirialContribution.ALL_PAIR_FORCES` (default) or
              :attr:`PairVirialContribution.CONSERVATIVE_ONLY`, as used for the
              equation of state by :cite:t:`groot_dissipative_1997`
     )pbdoc",
         py::arg("contribution") = dpd::PairVirialContribution::ALL_PAIR_FORCES)
    .def("get_pair_virial_contribution",
         &dpd::DPDSimulator::getPairVirialContribution,
         R"pbdoc(
          Get which pair forces enter the virial stress tensor and pressure.
     )pbdoc")
    .def("config_sigma",
         &dpd::DPDSimulator::configSigma,
         R"pbdoc(
          Configure the force-field (pair-style) parameter `\sigma` (and set `\gamma = 0.5 \sigma^2`).

          ``0`` switches the thermostat off, see :meth:`get_target_kbt`.
     )pbdoc",
         py::arg("sigma") = 3.)
    .def("config_gamma",
         &dpd::DPDSimulator::configGamma,
         R"pbdoc(
          Configure the DPD dissipative friction parameter `\gamma` independently of `\sigma`.
     )pbdoc",
         py::arg("gamma") = 4.5)
    .def("config_spring_constant",
         &dpd::DPDSimulator::configSpringConstant,
         R"pbdoc(
          Configure the force-field (bond-style) parameter `k`, the spring constant.

          :param k: Spring constant (must be finite and non-negative)
     )pbdoc",
         py::arg("k") = 2.)
    .def("config_lambda",
         &dpd::DPDSimulator::configLambda,
         R"pbdoc(
          Configure the modified velocity verlet integration parameter `\lambda`.

          :param l: Fraction of the time step for which the velocities entering the
              dissipative forces are extrapolated, within ``[0, 1]``
     )pbdoc",
         py::arg("l") = 0.65)
    .def("config_slipspring_high_cutoff",
         &dpd::DPDSimulator::configSlipspringHighCutoff,
         R"pbdoc(
          Configure the higher cut-off of how far a pair may be distanced for a slip-spring to be created.
     )pbdoc",
         py::arg("cutoff") = 2.)
    .def("config_slipspring_low_cutoff",
         &dpd::DPDSimulator::configSlipspringLowCutoff,
         R"pbdoc(
          Configure the lower cut-off of how far a pair may be distanced for a slip-spring to be created.
     )pbdoc",
         py::arg("cutoff") = 0.5)
    .def("config_box_deformation",
         &dpd::DPDSimulator::configBoxDeformation,
         R"pbdoc(
          Configure where to (incrementally) deform the box to during the next simulation run.
     )pbdoc",
         py::arg("target_box"))
    .def("deform_box_immediately",
         &dpd::DPDSimulator::deformBoxImmediately,
         ReleaseGil(),
         R"pbdoc(
          Affinely deform the box and all coordinates at once, and re-evaluate the forces and the stress tensor.

          :param new_box: The box to deform to
     )pbdoc",
         py::arg("new_box"))
    .def("reseed_randomness",
         &dpd::DPDSimulator::reseedRandomness,
         R"pbdoc(
          Restart all random number generators from a new seed.

          :param seed: The seed (an empty string for a random one)
     )pbdoc",
         py::arg("seed"))
    .def("set_num_omp_threads",
         &dpd::DPDSimulator::setNumOmpThreads,
         R"pbdoc(
          Set the number of OpenMP threads for the CPU backend.

          Each thread has its own random number stream. Runs with the same seed are
          reproducible for a fixed number of threads, but differ between numbers of threads.

          :param num_threads: Number of threads (by default, OpenMP decides)
     )pbdoc",
         py::arg("num_threads"))
    .def("get_num_omp_threads",
         &dpd::DPDSimulator::getNumOmpThreads,
         R"pbdoc(
          Get the number of OpenMP threads used by the CPU backend.
     )pbdoc")
#ifdef CEREALIZABLE
    .def_static(
      "read_restart_file",
      [](const std::string& filename) {
        return dpd::DPDSimulator::readRestartFile(filename);
      },
      ReleaseGil(),
      R"pbdoc(
          Read a restart file in order to continue a simulation.

          :param file: The file path to the restart file to read
     )pbdoc",
      py::arg("file"))
    .def("config_restart_output",
         &dpd::DPDSimulator::configRestartOutput,
         R"pbdoc(
          Set when to output a restart file.

          Note:
               The filename determines the type of serialization:
               .json, .xml are supported; other file endings will lead to binary serialization (fastest!).

          Caution:
               This method may not be backwards- nor forward-compatible.
               Use the same version of pylimer-tools if you want to be sure that things work.

          :param file: The file path to the restart file to write
          :param output_every: How often to write the restart file (default: 50000). Use 0 to stop writing it.
     )pbdoc",
         py::arg("file"),
         py::arg("output_every") = 50000)
    .def("write_restart_file",
         &dpd::DPDSimulator::writeRestartFile,
         ReleaseGil(),
         R"pbdoc(
          Explicitly force the writing of a restart file, now!

          :param file: The file path and name of the restart file to be written.
                       Can end in .xml, .json or anything else (-> binary)
     )pbdoc",
         py::arg("file"))
#endif
    .def("config_average_output",
         &dpd::DPDSimulator::configAverageOutput,
         R"pbdoc(
          Set which values to compute averages for.

          :param values: A list of OutputConfiguration structs specifying what to average
     )pbdoc",
         py::arg("values"))
    .def("config_auto_correlator_output",
         &dpd::DPDSimulator::configAutoCorrelatorOutput,
         R"pbdoc(
          Set which values to compute multiple-tau autocorrelation for.
          If you use this, you should cite :cite:t:`ramirez_efficient_2010`.

          :param values: a list of OutputConfiguration structs
          :param num_corr_in: Maximum number of correlation levels (cascaded coarse-graining blocks)
          :param p: Number of storage slots per correlation level
          :param m: Coarse-graining / decimation factor between consecutive levels
     )pbdoc",
         py::arg("values"),
         py::arg("num_corr_in") = 32,
         py::arg("p") = 16,
         py::arg("m") = 2)
    .def("config_step_output",
         &dpd::DPDSimulator::configStepOutput,
         R"pbdoc(
          Set which values to log.

          :param values: a list of OutputConfiguration structs
     )pbdoc",
         py::arg("values"))
    .def("config_shift_possibility_empty",
         &dpd::DPDSimulator::configShiftPossibilityEmpty,
         R"pbdoc(
          Configure whether a slip-spring end on a chain end may be proposed to
          hop off the chain, i.e., to stay where it is.

          With ``True``, a hop to a given neighbour is proposed with probability 1/2 from every
          bead. With ``False``, an end on a chain end is always proposed to move inwards; the
          acceptance is corrected for the resulting asymmetry.
         )pbdoc",
         py::arg("shift_possibility_empty") = true)
    .def("config_shift_one_at_a_time",
         &dpd::DPDSimulator::configShiftOneAtATime,
         R"pbdoc(
          Configure whether the two ends of a slip-spring are shifted in two
          separate moves (``True``) or in one combined move (``False``).

          A combined move changes the sum of the two bead indices by 0 or 2, i.e., shifts
          alone never change whether it is even or odd.
         )pbdoc",
         py::arg("shift_one_at_a_time") = false)
    .def("config_num_steps_mc",
         &dpd::DPDSimulator::configNumStepsMC,
         R"pbdoc(
          Configure the number of steps to do in one MC sequence.

          :param num_steps: Number of Monte Carlo steps per sequence
     )pbdoc",
         py::arg("num_steps") = 500)
    .def("config_num_steps_dpd",
         &dpd::DPDSimulator::configNumStepsDPD,
         R"pbdoc(
          Configure the number of steps to do in one DPD sequence.

          With ``with_MC=True``, an MC sequence runs whenever the global step
          (:meth:`get_current_timestep`) is a multiple of this number, so that
          splitting a run into several :meth:`run_simulation` calls keeps the ratio.

          :param num_steps: Number of DPD steps per sequence
     )pbdoc",
         py::arg("num_steps") = 500)
    .def("config_time_step",
         &dpd::DPDSimulator::configTimeStep,
         R"pbdoc(
          Configure the integration time step ``dt`` (must be finite and positive).

          :param dt: Simulation time step
     )pbdoc",
         py::arg("dt") = 0.06)
    .def("config_timestep",
         &dpd::DPDSimulator::configTimeStep,
         R"pbdoc(
          Configure the integration time step ``dt`` (must be finite and positive).

          :param dt: Simulation time step
     )pbdoc",
         py::arg("dt") = 0.06)
    .def("config_bond_formation",
         &dpd::DPDSimulator::configBondFormation,
         R"pbdoc(
          Configure how to do bond formation during the run.

          :param num_bonds_to_form: The nr of bonds to form in total. Use 0 to stop bond formation.
          :param max_bonds_per_atom_type: The nr of bonds each atom type may have at most (e.g., 2 for strand atoms, 4 for a tertiary crosslinker).
              Must not be below the current nr of bonds, unless ``num_bonds_to_form`` is 0.
          :param bond_formation_dist: The maximum distance allowed to form bonds
          :param attempt_bond_formation_every: attempt to form bonds every this many steps during the simulation run
          :param atom_type_form_from: The atom type to start forming bonds from.
          :param atom_type_form_to: The atom type to start forming bonds to.
          :param allow_intramolecular: Whether bonds may form between two atoms that
              belonged to the same molecule (connected component of the bonds) when
              the simulator was constructed. Set to ``False`` to only link different
              chains, as in :cite:t:`schneider_simulation_2021`.
         )pbdoc",
         py::arg("num_bonds_to_form"),
         py::arg("max_bonds_per_atom_type"),
         py::kw_only(),
         py::arg("bond_formation_dist") = 1.1,
         py::arg("attempt_bond_formation_every") = 10,
         py::arg("atom_type_form_from") = 2,
         py::arg("atom_type_form_to") = 1,
         py::arg("allow_intramolecular") = true)
    .def("get_nr_of_bonds_to_form",
         &dpd::DPDSimulator::getNrOfBondsToForm,
         R"pbdoc(
          Get the number of bonds that are configured to have to be formed.
     )pbdoc")
    .def("config_allow_relocation_in_network",
         &dpd::DPDSimulator::configAllowRelocationInNetwork,
         R"pbdoc(
          Configure whether a relocation step may happen when a slip-spring has ended at a crosslink.

          If enabled, beads next to a crosslink act like chain ends: slip-springs on them may
          relocate, and may be relocated to them. Crosslinks are all beads that slip-springs
          cannot move to, see :meth:`config_slip_spring_crosslink_handling`.

          :param allow_relocation_in_network: Whether to allow relocation in the network or not.
         )pbdoc",
         py::arg("allow_relocation_in_network") = false)
    .def("start_measuring_msd_for_atoms",
         &dpd::DPDSimulator::startMeasuringMSDForAtoms,
         R"pbdoc(
          Set a new origin for measuring the mean square displacement for a specified set of atoms

          :param atom_ids: The IDs of the atoms to average over (at least one)
         )pbdoc",
         py::arg("atom_ids"))
    .def("get_universe",
         &dpd::DPDSimulator::getUniverse,
         ReleaseGil(),
         R"pbdoc(
     Get a universe instance from the current coordinates (and connectivity).

     :param with_slipsprings: Whether to include slip-springs in the returned universe (default: True)
    )pbdoc",
         py::arg("with_slipsprings") = true)
    .def("refresh_current_state",
         &dpd::DPDSimulator::refreshCurrentState,
         ReleaseGil(),
         R"pbdoc(
          Re-evaluate the forces and the stress tensor for the current coordinates.

          :meth:`run_simulation` does this by itself if force-field parameters changed.
          Call it to read the stress tensor with the new parameters before running.
     )pbdoc")
    .def("get_timestep",
         &dpd::DPDSimulator::getTimestep,
         R"pbdoc(
          Get the timestep used in the simulation.

          :return: The simulation timestep value
         )pbdoc")
    .def("get_current_timestep",
         &dpd::DPDSimulator::getCurrentTimestep,
         R"pbdoc(
          Get the current timestep number.

          :return: The current timestep index
         )pbdoc")
    .def("get_current_time",
         &dpd::DPDSimulator::getCurrentTime,
         R"pbdoc(
          Get the current accumulated simulation time.

          :param current_step: Unused step parameter (for OutputSupportingSimulation interface compatibility)
          :return: Current simulation time
         )pbdoc",
         py::arg("current_step") = 0.0)
    .def("get_temperature",
         &dpd::DPDSimulator::getTemperature,
         R"pbdoc(
          Get the current system temperature.

          :return: The current temperature of the system
         )pbdoc")
    .def("get_bond_lengths",
         &dpd::DPDSimulator::getBondLengths,
         R"pbdoc(
          Get the lengths of all bonds in the system.

          :return: Vector containing the length of each bond
         )pbdoc")
    .def("get_coordinates",
         &dpd::DPDSimulator::getCoordinates,
         R"pbdoc(
          Get the current particle coordinates.

          :return: Vector of particle coordinates (x1,y1,z1,x2,y2,z2,...)
         )pbdoc")
    .def("get_spring_constant",
         &dpd::DPDSimulator::getSpringConstant,
         R"pbdoc(
          Get the current spring constant value.

          :return: The current spring constant for bond interactions
         )pbdoc")
    .def("get_shift_one_at_a_time",
         &dpd::DPDSimulator::getShiftOneAtATime,
         R"pbdoc(
          Get whether slip-springs are shifted one at a time.

          :return: True if shifting one at a time, False otherwise
         )pbdoc")
    .def("get_nr_of_slip_springs",
         &dpd::DPDSimulator::getNumSlipSprings,
         R"pbdoc(
          Get the current number of slip-springs in the system.

          :return: Number of slip-springs
         )pbdoc")
    .def("get_nr_of_atoms",
         &dpd::DPDSimulator::getNumAtoms,
         R"pbdoc(
          Get the total number of atoms in the system.

          :return: Total number of atoms
         )pbdoc")
    .def("get_nr_of_extra_atoms",
         &dpd::DPDSimulator::getNumExtraAtoms,
         R"pbdoc(
          Get the number of extra atoms (always 0 for DPD simulations).

          :return: Number of extra atoms
         )pbdoc")
    .def("get_nr_of_bonds",
         &dpd::DPDSimulator::getNumBonds,
         R"pbdoc(
          Get the number of regular bonds (excluding slip-springs).

          :return: Number of regular bonds
         )pbdoc")
    .def("get_nr_of_extra_bonds",
         &dpd::DPDSimulator::getNumExtraBonds,
         R"pbdoc(
          Get the number of extra bonds (slip-springs).

          :return: Number of slip-springs
         )pbdoc")
    .def("get_stress_tensor",
         &dpd::DPDSimulator::getStressTensor,
         R"pbdoc(
          Get the current stress tensor, as pressure tensor
          :math:`\mathbf{P} = -\boldsymbol{\sigma}`.

          It is positive in compression, i.e., has the opposite sign of the Cauchy stress
          returned by :class:`MEHPSimulator`. The pressure is a third of its trace.

          :return: 3x3 pressure tensor matrix
         )pbdoc")
    .def("get_nr_of_steps_dpd",
         &dpd::DPDSimulator::getNumStepsDPD,
         R"pbdoc(
          Get the configured number of DPD steps per sequence.

          :return: Number of DPD steps
         )pbdoc")
    .def("get_nr_of_steps_mc",
         &dpd::DPDSimulator::getNumStepsMC,
         R"pbdoc(
          Get the configured number of Monte Carlo steps per sequence.

          :return: Number of MC steps
         )pbdoc")
    .def("get_volume",
         &dpd::DPDSimulator::getVolume,
         R"pbdoc(
          Get the current system volume.

          :return: Current simulation box volume
         )pbdoc")
    .def("get_slip_spring_bond_type",
         &dpd::DPDSimulator::getSlipSpringBondType,
         R"pbdoc(
          Get the bond type identifier used for slip-springs.

          :return: Bond type for slip-springs
         )pbdoc")
    .def("get_velocities",
         &dpd::DPDSimulator::getVelocities,
         R"pbdoc(
          Get the current particle velocities.

          :return: Vector of particle velocities (vx1,vy1,vz1,vx2,vy2,vz2,...)
         )pbdoc")
    .def("get_target_kbt",
         &dpd::DPDSimulator::getTargetKbT,
         R"pbdoc(
          Get the target thermal energy :math:`k_B T = \sigma^2 / (2 \gamma)` configured on the DPD thermostat,
          at which the slip-spring Monte Carlo moves are sampled in :meth:`run_simulation`.

          Without thermostat (:math:`\sigma = \gamma = 0`), this is the current kinetic temperature.

          :return: Target thermal energy :math:`k_B T`
         )pbdoc")
    .def("get_sigma",
         &dpd::DPDSimulator::getSigma,
         R"pbdoc(
          Get the configured DPD random force noise amplitude `\sigma`.
         )pbdoc")
    .def("get_dpd_gamma",
         &dpd::DPDSimulator::getDpdGamma,
         R"pbdoc(
          Get the configured DPD dissipative friction coefficient `\gamma`.
         )pbdoc")
    .def("get_num_shifts",
         &dpd::DPDSimulator::getNumShifts,
         R"pbdoc(
          Get the number of accepted slip-spring shift moves in the most recent MC sequence.
         )pbdoc")
    .def("get_num_relocations",
         &dpd::DPDSimulator::getNumRelocations,
         R"pbdoc(
          Get the number of accepted slip-spring relocation moves in the most recent MC sequence.
         )pbdoc")
    .def("get_shift_possibility_empty",
         &dpd::DPDSimulator::getShiftPossibilityEmpty,
         R"pbdoc(
          Get whether shifting to empty positions is allowed.

          :return: True if shifting to empty positions is allowed
         )pbdoc")
    .def("validate_neighbour_list",
         &dpd::DPDSimulator::validateNeighbourlist,
         R"pbdoc(
          Validate the neighbor list consistency for debugging purposes.

          :param cutoff: Cutoff distance for validation
         )pbdoc",
         py::arg("cutoff"))
    .def("validate_state",
         &dpd::DPDSimulator::validateState,
         R"pbdoc(
          Validate the current simulation state for debugging purposes.
          
          Checks internal data structure consistency and throws exceptions if issues are found.
         )pbdoc")
    .def("config_backend",
         &dpd::DPDSimulator::configBackend,
         R"pbdoc(
          Configure the compute backend for DPD force evaluation and integration.

          :param backend: Compute backend (``DPDBackend.CPU``, ``DPDBackend.METAL``, or ``DPDBackend.AUTO``)
         )pbdoc",
         py::arg("backend"))
    .def("get_backend",
         &dpd::DPDSimulator::getBackend,
         R"pbdoc(
          Get the configured compute backend.

          :return: Configured :class:`DPDBackend`
         )pbdoc")
    .def("get_effective_backend",
         &dpd::DPDSimulator::getEffectiveBackend,
         R"pbdoc(
          Get the effective compute backend after resolving ``DPDBackend.AUTO``.

          :return: Resolved :class:`DPDBackend` (``CPU`` or ``METAL``)
         )pbdoc")
    .def_static("is_metal_available",
                &dpd::DPDSimulator::isMetalAvailable,
                R"pbdoc(
          Check whether the Metal GPU DPD backend is available on this system.

          :return: ``True`` if Metal GPU acceleration is available
         )pbdoc")
    .def("reset_metal_profile_timings",
         &dpd::DPDSimulator::resetMetalProfileTimings,
         R"pbdoc(
          Reset accumulated Metal GPU profiling timings.
         )pbdoc")
    .def("get_metal_gpu_kernel_ms",
         &dpd::DPDSimulator::getMetalGpuKernelMs,
         R"pbdoc(
          Get accumulated Metal GPU kernel execution time in milliseconds.
         )pbdoc")
    .def("get_metal_host_sync_ms",
         &dpd::DPDSimulator::getMetalHostSyncMs,
         R"pbdoc(
          Get accumulated Metal host synchronization time in milliseconds.
         )pbdoc")
    .def("config_verlet_skin",
         &dpd::DPDSimulator::configVerletSkin,
         R"pbdoc(
          Configure the Verlet skin distance added to the pair cutoff.

          Set to ``0.0`` to disable Verlet pair caching and evaluate the
          half-shell directly every step. Use :meth:`config_verlet_skin_mode`
          to return to the automatic choice.

          :param skin: Non-negative finite skin distance (default: ``0.4``)
         )pbdoc",
         py::arg("skin") = 0.4)
    .def("config_verlet_skin_mode",
         &dpd::DPDSimulator::configVerletSkinMode,
         R"pbdoc(
          Configure whether the Verlet skin is chosen from the time step.

          :param mode: :attr:`VerletSkinMode.AUTO` (the default of the simulator), or
              :attr:`VerletSkinMode.FIXED` for the last skin passed to :meth:`config_verlet_skin`
         )pbdoc",
         py::arg("mode"))
    .def("get_verlet_skin_mode",
         &dpd::DPDSimulator::getVerletSkinMode,
         R"pbdoc(
          Get how the Verlet skin distance is chosen.
         )pbdoc")
    .def("get_verlet_skin",
         &dpd::DPDSimulator::getVerletSkin,
         R"pbdoc(
          Get the configured Verlet skin distance.
         )pbdoc")
    .def("get_verlet_rebuild_count",
         &dpd::DPDSimulator::getVerletRebuildCount,
         R"pbdoc(
          Get the number of Verlet neighbour list rebuilds performed so far.
         )pbdoc")
    .def("__repr__",
         [](const dpd::DPDSimulator& sim) -> std::string {
           std::ostringstream oss;
           oss << "DPDSimulator(nr_of_atoms=" << sim.getNumAtoms()
               << ", nr_of_bonds=" << sim.getNumBonds()
               << ", nr_of_slip_springs=" << sim.getNumSlipSprings()
               << ", timestep=" << sim.getCurrentTimestep() << ")";
           return oss.str();
         })
#ifdef CEREALIZABLE
    .def(py::pickle(
      [](const dpd::DPDSimulator& sim) {
        return py::make_tuple(
          py::bytes(pylimer_tools::utils::serializeToString(sim)));
      },
      [](const py::tuple& state) {
        if (state.size() != 1) {
          throw std::invalid_argument("Invalid DPDSimulator pickle state.");
        }
        return dpd::DPDSimulator::readRestartString(
          state[0].cast<std::string>());
      }))
#endif
    ;

  py::native_enum<RouseSolverType>(
    m,
    "RouseSolverType",
    "enum.Enum",
    "Linear solver algorithm for implicit Rouse/Brownian time-stepping.")
    .value("AUTO",
           RouseSolverType::AUTO,
           "DIRECT_LDLT or CONJUGATE_GRADIENT, whichever is estimated to be "
           "faster for the topology and the time step, and fits into memory")
    .value(
      "DIRECT_LDLT", RouseSolverType::DIRECT_LDLT, "Direct sparse LDLT solver")
    .value("DIRECT_LLT",
           RouseSolverType::DIRECT_LLT,
           "Direct sparse SimplicialLLT solver")
    .value("CONJUGATE_GRADIENT",
           RouseSolverType::CONJUGATE_GRADIENT,
           "Iterative Conjugate Gradient solver")
    .finalize();

  py::native_enum<RouseUnwrapMode>(
    m,
    "RouseUnwrapMode",
    "enum.Enum",
    "How to get free-space coordinates from the wrapped ones of a Universe.")
    .value("AUTO",
           RouseUnwrapMode::AUTO,
           "IMAGE_FLAGS if any image flag of the universe is non-zero, else "
           "BOND_CONTOUR")
    .value(
      "IMAGE_FLAGS",
      RouseUnwrapMode::IMAGE_FLAGS,
      "Use the image flags. Bonds can have any length, but every bond must "
      "be described correctly by the flags of its atoms.")
    .value("BOND_CONTOUR",
           RouseUnwrapMode::BOND_CONTOUR,
           "Ignore the image flags, and walk along the bonds of each molecule. "
           "Bonds must be shorter than half the box.")
    .finalize();

  py::class_<RouseSimulationResult, py::smart_holder>(m,
                                                      "RouseSimulationResult",
                                                      R"pbdoc(
      Output container for Rouse dynamics simulation runs.
    )pbdoc")
    .def_readonly(
      "times", &RouseSimulationResult::times, "Sampled simulation times.")
    .def_readonly("msd",
                  &RouseSimulationResult::msd,
                  "Bead mean-squared displacement at sampled times.")
    .def_readonly("msd_center_of_mass",
                  &RouseSimulationResult::msdCenterOfMass,
                  "Center-of-mass mean-squared displacement at sampled times.")
    .def_readonly(
      "end_to_end_correlation",
      &RouseSimulationResult::endToEndCorrelation,
      "Normalized end-to-end vector autocorrelation at sampled times.")
    .def_readonly(
      "trajectory",
      &RouseSimulationResult::trajectory,
      "List of (N, 3) position matrices if save_trajectory was enabled. These "
      "are read-only views that keep the result alive, not copies.")
    .def("__repr__",
         [](const RouseSimulationResult& r) -> std::string {
           std::ostringstream oss;
           oss << "RouseSimulationResult(num_samples=" << r.times.size()
               << ", num_trajectory_frames=" << r.trajectory.size() << ")";
           return oss.str();
         })
    .def(py::pickle(
      [](const RouseSimulationResult& result) {
        return py::make_tuple(result.times,
                              result.msd,
                              result.msdCenterOfMass,
                              result.endToEndCorrelation,
                              result.trajectory);
      },
      [](const py::tuple& state) {
        INVALIDARG_EXP_IFN(state.size() == 5,
                           "Invalid state of a RouseSimulationResult");
        return RouseSimulationResult{
          state[0].cast<Eigen::VectorXd>(),
          state[1].cast<Eigen::VectorXd>(),
          state[2].cast<Eigen::VectorXd>(),
          state[3].cast<Eigen::VectorXd>(),
          state[4].cast<std::vector<Eigen::MatrixXd>>()
        };
      }));

  py::class_<RouseBrownianSimulator, py::smart_holder>(m,
                                                       "RouseBrownianSimulator",
                                                       R"pbdoc(
      Implicit time-stepping Rouse and Brownian dynamics simulator for polymer chains
      and general spring networks.
    )pbdoc")
    .def(py::init<const std::vector<size_t>&,
                  const std::vector<size_t>&,
                  double,
                  double,
                  double,
                  double,
                  size_t,
                  const std::vector<double>&>(),
         ReleaseGil(),
         R"pbdoc(
           Construct from edge lists (spring_from, spring_to), friction gamma,
           spring constant k, temperature T, time step dt, optional num_nodes,
           and optional edge weights.

           :param spring_from: Source node indices of springs
           :param spring_to: Target node indices of springs
           :param gamma: Bead friction coefficient
           :param k: Hookean spring constant
           :param T: Temperature
           :param dt: Integration time step
           :param num_nodes: Total number of nodes (deduced if 0)
           :param weights: Optional positive edge weights (defaults to 1.0)
         )pbdoc",
         py::arg("spring_from"),
         py::arg("spring_to"),
         py::arg("gamma") = 1.0,
         py::arg("k") = 1.0,
         py::arg("T") = 1.0,
         py::arg("dt") = 0.01,
         py::arg("num_nodes") = 0,
         py::arg("weights") = std::vector<double>{})
    .def(py::init<const Eigen::SparseMatrix<double>&,
                  double,
                  double,
                  double,
                  double>(),
         ReleaseGil(),
         R"pbdoc(
           Construct from a pre-assembled sparse scalar graph Laplacian matrix L.

           :param L: Symmetric positive semidefinite graph Laplacian matrix
           :param gamma: Bead friction coefficient
           :param k: Hookean spring constant
           :param T: Temperature
           :param dt: Integration time step
         )pbdoc",
         py::arg("L"),
         py::arg("gamma") = 1.0,
         py::arg("k") = 1.0,
         py::arg("T") = 1.0,
         py::arg("dt") = 0.01)
    .def(
      py::init<const pe::Universe&,
               double,
               double,
               double,
               double,
               RouseUnwrapMode>(),
      ReleaseGil(),
      R"pbdoc(
           Construct from a Universe's atom-bond graph and initial coordinates.
           The coordinates are unwrapped once, as the dynamics run in free space
           without periodic boundary conditions. Structures that are connected
           to their own periodic images (percolating networks, box-spanning
           loops) have no equivalent in free space: some of their bonds start
           out stretched by about the box length, and contract.

           :param universe: Universe instance
           :param gamma: Bead friction coefficient
           :param k: Hookean spring constant
           :param T: Temperature
           :param dt: Integration time step
           :param unwrap_mode: How to unwrap the coordinates
         )pbdoc",
      py::arg("universe"),
      py::arg("gamma") = 1.0,
      py::arg("k") = 1.0,
      py::arg("T") = 1.0,
      py::arg("dt") = 0.01,
      py::arg_v("unwrap_mode", RouseUnwrapMode::AUTO, "RouseUnwrapMode.AUTO"))
    .def_static("from_matrix",
                &RouseBrownianSimulator::fromMatrix,
                ReleaseGil(),
                R"pbdoc(
        Create a RouseBrownianSimulator from a sparse graph Laplacian matrix L.

        :param L: Symmetric positive semidefinite graph Laplacian matrix
        :param gamma: Bead friction coefficient
        :param k: Hookean spring constant
        :param T: Temperature
        :param dt: Integration time step
        :return: RouseBrownianSimulator instance
      )pbdoc",
                py::arg("L"),
                py::arg("gamma") = 1.0,
                py::arg("k") = 1.0,
                py::arg("T") = 1.0,
                py::arg("dt") = 0.01)
    .def_static(
      "from_universe",
      &RouseBrownianSimulator::fromUniverse,
      ReleaseGil(),
      R"pbdoc(
        Create a RouseBrownianSimulator from a Universe's 0-based atom-bond graph
        and coordinates.

        The coordinates are unwrapped once, see the constructor; the dynamics run
        in unbounded 3D free space without periodic boundary conditions or
        minimum-image wrapping.

        :param universe: Universe instance
        :param gamma: Bead friction coefficient
        :param k: Hookean spring constant
        :param T: Temperature
        :param dt: Integration time step
        :param unwrap_mode: How to unwrap the coordinates
        :return: RouseBrownianSimulator instance
      )pbdoc",
      py::arg("universe"),
      py::arg("gamma") = 1.0,
      py::arg("k") = 1.0,
      py::arg("T") = 1.0,
      py::arg("dt") = 0.01,
      py::arg_v("unwrap_mode", RouseUnwrapMode::AUTO, "RouseUnwrapMode.AUTO"))
    .def_static("create_linear_chain",
                &RouseBrownianSimulator::createLinearChain,
                ReleaseGil(),
                R"pbdoc(
        Create a RouseBrownianSimulator for a linear chain of num_nodes beads.
      )pbdoc",
                py::arg("num_nodes"),
                py::arg("gamma") = 1.0,
                py::arg("k") = 1.0,
                py::arg("T") = 1.0,
                py::arg("dt") = 0.01)
    .def_static("create_ring",
                &RouseBrownianSimulator::createRing,
                ReleaseGil(),
                R"pbdoc(
        Create a RouseBrownianSimulator for a ring polymer of num_nodes beads.
      )pbdoc",
                py::arg("num_nodes"),
                py::arg("gamma") = 1.0,
                py::arg("k") = 1.0,
                py::arg("T") = 1.0,
                py::arg("dt") = 0.01)
    .def_static("create_complete",
                &RouseBrownianSimulator::createComplete,
                ReleaseGil(),
                R"pbdoc(
        Create a RouseBrownianSimulator for a complete graph K_N of num_nodes beads.

        :param num_nodes: Number of nodes in the complete graph (at least 2)
        :param gamma: Bead friction coefficient
        :param k: Hookean spring constant
        :param T: Temperature
        :param dt: Integration time step
        :return: RouseBrownianSimulator instance
      )pbdoc",
                py::arg("num_nodes"),
                py::arg("gamma") = 1.0,
                py::arg("k") = 1.0,
                py::arg("T") = 1.0,
                py::arg("dt") = 0.01)
    .def_static("create_star",
                &RouseBrownianSimulator::createStar,
                ReleaseGil(),
                R"pbdoc(
        Create a RouseBrownianSimulator for a star polymer with num_arms arms of arm_length bonds each.
      )pbdoc",
                py::arg("num_arms"),
                py::arg("arm_length") = 1,
                py::arg("gamma") = 1.0,
                py::arg("k") = 1.0,
                py::arg("T") = 1.0,
                py::arg("dt") = 0.01)
    .def("get_nr_of_nodes",
         &RouseBrownianSimulator::getNrOfNodes,
         "Get the number of nodes (beads) in the simulator.")
    .def("get_gamma",
         &RouseBrownianSimulator::getGamma,
         "Get the friction coefficient gamma.")
    .def("get_k",
         &RouseBrownianSimulator::getK,
         "Get the Hookean spring constant k.")
    .def("get_temperature",
         &RouseBrownianSimulator::getTemperature,
         "Get the temperature T.")
    .def("get_dt",
         &RouseBrownianSimulator::getDt,
         "Get the integration time step dt.")
    .def("get_kb",
         &RouseBrownianSimulator::getKB,
         "Get the Boltzmann constant kB.")
    .def("get_diffusion_coefficient",
         &RouseBrownianSimulator::getDiffusionCoefficient,
         "Get the bead diffusion coefficient D = kB * T / gamma.")
    .def("get_solver_type",
         &RouseBrownianSimulator::getSolverType,
         "Get the selected linear solver type (possibly AUTO).")
    .def("get_effective_solver_type",
         &RouseBrownianSimulator::getEffectiveSolverType,
         "Get the linear solver type used with the current parameters, i.e., "
         "with AUTO resolved.")
    .def("get_cg_tolerance",
         &RouseBrownianSimulator::getCGTolerance,
         "Get the relative residual tolerance for Conjugate Gradient solves.")
    .def("get_cg_max_iterations",
         &RouseBrownianSimulator::getCGMaxIterations,
         "Get the maximum iteration limit for Conjugate Gradient solves.")
    .def("set_parameters",
         &RouseBrownianSimulator::setParameters,
         "Set gamma, k, T, and dt simultaneously.",
         py::arg("gamma"),
         py::arg("k"),
         py::arg("T"),
         py::arg("dt"))
    .def("set_gamma",
         &RouseBrownianSimulator::setGamma,
         "Set the friction coefficient gamma.",
         py::arg("gamma"))
    .def("set_k",
         &RouseBrownianSimulator::setK,
         "Set the Hookean spring constant k.",
         py::arg("k"))
    .def("set_temperature",
         &RouseBrownianSimulator::setTemperature,
         "Set the temperature T.",
         py::arg("T"))
    .def("set_dt",
         &RouseBrownianSimulator::setDt,
         "Set the integration time step dt.",
         py::arg("dt"))
    .def("set_kb",
         &RouseBrownianSimulator::setKB,
         "Set the Boltzmann constant kB.",
         py::arg("kb"))
    .def("set_solver_type",
         &RouseBrownianSimulator::setSolverType,
         "Set the linear solver algorithm used for implicit time-stepping.",
         py::arg("solver_type"))
    .def("set_cg_tolerance",
         &RouseBrownianSimulator::setCGTolerance,
         "Set the relative residual tolerance (> 0) for Conjugate Gradient "
         "solves.",
         py::arg("tol"))
    .def(
      "set_cg_max_iterations",
      &RouseBrownianSimulator::setCGMaxIterations,
      "Set the maximum iteration count (>= 1) for Conjugate Gradient solves.",
      py::arg("max_iter"))
    .def("set_seed",
         &RouseBrownianSimulator::setSeed,
         "Set the random number generator seed for thermal noise.",
         py::arg("seed"))
    .def("set_positions",
         &RouseBrownianSimulator::setPositions,
         "Set the (N, 3) bead positions matrix.",
         py::arg("positions"))
    .def("set_positions_flattened",
         &RouseBrownianSimulator::setPositionsFlattened,
         "Set bead positions from a flattened 3N vector.",
         py::arg("positions"),
         py::arg("interleaved") = true)
    .def("get_positions",
         &RouseBrownianSimulator::getPositions,
         "Get the (N, 3) bead positions matrix.")
    .def("get_positions_flattened",
         &RouseBrownianSimulator::getPositionsFlattened,
         "Get bead positions as a flattened 3N vector.",
         py::arg("interleaved") = true)
    .def("initialize_linear_positions",
         &RouseBrownianSimulator::initializeLinearPositions,
         "Initialize bead positions spaced along a Cartesian axis (Axis.X, "
         "Axis.Y, or Axis.Z).",
         py::arg("bond_length") = 1.0,
         py::arg_v("axis", pe::Axis::X, "Axis.X"))
    .def("initialize_random_walk",
         &RouseBrownianSimulator::initializeRandomWalk,
         "Initialize bead positions as a 3D random walk.",
         py::arg("bond_length") = 1.0,
         py::arg("seed") = 42)
    .def("get_laplacian",
         &RouseBrownianSimulator::getLaplacian,
         "Get the sparse graph Laplacian matrix L.")
    .def(
      "get_shifted_matrix",
      &RouseBrownianSimulator::getShiftedMatrix,
      "Get the shifted implicit stepping matrix A = I + dt * (k / gamma) * L.")
    .def("step",
         interruptible(&RouseBrownianSimulator::step),
         "Advance the simulation by num_steps implicit Brownian steps.",
         py::arg("num_steps") = 1)
    .def("step_with_external_forces",
         interruptible(&RouseBrownianSimulator::stepWithExternalForces),
         "Advance the simulation by num_steps under external forces and "
         "thermal noise.",
         py::arg("forces"),
         py::arg("num_steps") = 1)
    .def("step_deterministic",
         interruptible(&RouseBrownianSimulator::stepDeterministic),
         "Advance the simulation by num_steps deterministic relaxation steps "
         "(without thermal noise).",
         py::arg("num_steps") = 1)
    .def("step_deterministic_with_external_forces",
         interruptible(
           &RouseBrownianSimulator::stepDeterministicWithExternalForces),
         "Advance the simulation by num_steps deterministic steps under "
         "external forces.",
         py::arg("forces"),
         py::arg("num_steps") = 1)
    .def("get_center_of_mass",
         &RouseBrownianSimulator::getCenterOfMass,
         "Compute the 3D center of mass of all nodes.")
    .def(
      "get_end_to_end_vector",
      &RouseBrownianSimulator::getEndToEndVector,
      "Compute the 3D vector from node_a to node_b (None defaults to N - 1).",
      py::arg("node_a") = 0,
      py::arg("node_b") = std::nullopt)
    .def("get_end_to_end_distance",
         &RouseBrownianSimulator::getEndToEndDistance,
         "Compute the Euclidean distance between node_a and node_b (None "
         "defaults to N - 1).",
         py::arg("node_a") = 0,
         py::arg("node_b") = std::nullopt)
    .def("get_radius_of_gyration",
         &RouseBrownianSimulator::getRadiusOfGyration,
         "Compute the radius of gyration of the current bead configuration.")
    .def("get_potential_energy",
         &RouseBrownianSimulator::getPotentialEnergy,
         "Compute the harmonic spring potential energy of the current "
         "configuration.")
    .def(
      "run",
      interruptible(&RouseBrownianSimulator::run),
      "Run the simulation for total_steps and record dynamical observables "
      "every sample_interval steps (end_to_end_node_b=None defaults to N - 1).",
      py::arg("total_steps"),
      py::arg("sample_interval") = 1,
      py::arg("save_trajectory") = false,
      py::arg("end_to_end_node_a") = 0,
      py::arg("end_to_end_node_b") = std::nullopt)
    .def_static("compute_msd",
                &RouseBrownianSimulator::computeMSD,
                ReleaseGil(),
                "Compute bead mean-squared displacement from a trajectory of "
                "(N, 3) position matrices.",
                py::arg("trajectory"),
                py::arg("time_averaged") = false)
    .def_static("compute_center_of_mass_msd",
                &RouseBrownianSimulator::computeCenterOfMassMSD,
                ReleaseGil(),
                "Compute center-of-mass mean-squared displacement from a "
                "trajectory of (N, 3) position matrices.",
                py::arg("trajectory"),
                py::arg("time_averaged") = false)
    .def_static("compute_end_to_end_autocorrelation",
                &RouseBrownianSimulator::computeEndToEndAutocorrelation,
                ReleaseGil(),
                "Compute normalized end-to-end vector autocorrelation from a "
                "trajectory of (N, 3) position matrices (node_b=None defaults "
                "to N - 1).",
                py::arg("trajectory"),
                py::arg("node_a") = 0,
                py::arg("node_b") = std::nullopt,
                py::arg("time_averaged") = false)
    .def("__repr__", [](const RouseBrownianSimulator& s) -> std::string {
      std::ostringstream oss;
      oss << "RouseBrownianSimulator(nr_of_nodes=" << s.getNrOfNodes()
          << ", gamma=" << s.getGamma() << ", k=" << s.getK()
          << ", T=" << s.getTemperature() << ", dt=" << s.getDt() << ")";
      return oss.str();
    });
}

#endif /* PYBIND_CALC_H */
