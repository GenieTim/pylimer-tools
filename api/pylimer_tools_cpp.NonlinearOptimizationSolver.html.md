# NonlinearOptimizationSolver

### *class* pylimer_tools_cpp.NonlinearOptimizationSolver(self: [pylimer_tools_cpp.NonlinearOptimizationSolver](#pylimer_tools_cpp.NonlinearOptimizationSolver), config: [pylimer_tools_cpp.MEHPNonlinearSolverConfig](pylimer_tools_cpp.MEHPNonlinearSolverConfig.html.md#pylimer_tools_cpp.MEHPNonlinearSolverConfig) = MEHPNonlinearSolverConfig())

Bases: [`MEHPSolver`](pylimer_tools_cpp.MEHPSolver.html.md#pylimer_tools_cpp.MEHPSolver)

General nonlinear energy minimization solver for MEHP networks using Newton-CG or NLopt.

### Attributes Summary

| [`config`](#pylimer_tools_cpp.NonlinearOptimizationSolver.config)   |    |
|-----------------------------------------------------------|----|

### Methods Summary

| [`get_config`](#pylimer_tools_cpp.NonlinearOptimizationSolver.get_config)(self)                              |                                                                  |
|------------------------------------------------------------------------------------------------|------------------------------------------------------------------|
| [`set_config`](#pylimer_tools_cpp.NonlinearOptimizationSolver.set_config)(self, config)                      |                                                                  |
| [`solve`](#pylimer_tools_cpp.NonlinearOptimizationSolver.solve)(self, net, u, force_evaluator[, is_2d]) | Solve for equilibrium link displacements on net starting from u. |

### Attributes Documentation

#### config

### Methods Documentation

#### get_config(self: [pylimer_tools_cpp.NonlinearOptimizationSolver](#pylimer_tools_cpp.NonlinearOptimizationSolver)) → [pylimer_tools_cpp.MEHPNonlinearSolverConfig](pylimer_tools_cpp.MEHPNonlinearSolverConfig.html.md#pylimer_tools_cpp.MEHPNonlinearSolverConfig)

#### set_config(self: [pylimer_tools_cpp.NonlinearOptimizationSolver](#pylimer_tools_cpp.NonlinearOptimizationSolver), config: [pylimer_tools_cpp.MEHPNonlinearSolverConfig](pylimer_tools_cpp.MEHPNonlinearSolverConfig.html.md#pylimer_tools_cpp.MEHPNonlinearSolverConfig)) → [None](https://docs.python.org/3/builtins/constants.html#None)

#### solve(self: [pylimer_tools_cpp.MEHPSolver](pylimer_tools_cpp.MEHPSolver.html.md#pylimer_tools_cpp.MEHPSolver), net: [pylimer_tools_cpp.MEHPNetwork](pylimer_tools_cpp.MEHPNetwork.html.md#pylimer_tools_cpp.MEHPNetwork), u: numpy.typing.NDArray[numpy.float64], force_evaluator: [pylimer_tools_cpp.MEHPForceEvaluator](pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator), is_2d: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [pylimer_tools_cpp.MEHPSolveResult](pylimer_tools_cpp.MEHPSolveResult.html.md#pylimer_tools_cpp.MEHPSolveResult)

Solve for equilibrium link displacements on net starting from u.

* **Parameters:**
  **u** – Displacements (writeable, one-dimensional float64 array), updated in-place.
  If links are removed, the leading `3 * net.nr_of_links` entries are the
  displacements of the remaining links, and all others are set to NaN.
* **Raises:**
  * [**TypeError**](https://docs.python.org/3/builtins/exceptions.html#TypeError) – If `u` is not a float64 array
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If `u` is read-only or not one-dimensional
