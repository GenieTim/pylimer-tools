# SlipLinkRelaxationSolver

### *class* pylimer_tools_cpp.SlipLinkRelaxationSolver(self: [pylimer_tools_cpp.SlipLinkRelaxationSolver](#pylimer_tools_cpp.SlipLinkRelaxationSolver), config: [pylimer_tools_cpp.MEHPSlipLinkSolverConfig](pylimer_tools_cpp.MEHPSlipLinkSolverConfig.html.md#pylimer_tools_cpp.MEHPSlipLinkSolverConfig) = MEHPSlipLinkSolverConfig())

Bases: [`MEHPSolver`](pylimer_tools_cpp.MEHPSolver.html.md#pylimer_tools_cpp.MEHPSolver)

Iterative alternating coordinate and contour-partition relaxation solver for slip-link networks.

### Attributes Summary

| [`config`](#pylimer_tools_cpp.SlipLinkRelaxationSolver.config)   |    |
|-----------------------------------------------------------|----|

### Methods Summary

| [`get_config`](#pylimer_tools_cpp.SlipLinkRelaxationSolver.get_config)(self)                              |                                                                  |
|------------------------------------------------------------------------------------------------|------------------------------------------------------------------|
| [`set_config`](#pylimer_tools_cpp.SlipLinkRelaxationSolver.set_config)(self, config)                      |                                                                  |
| [`solve`](#pylimer_tools_cpp.SlipLinkRelaxationSolver.solve)(self, net, u, force_evaluator[, is_2d]) | Solve for equilibrium link displacements on net starting from u. |

### Attributes Documentation

#### config

### Methods Documentation

#### get_config(self: [pylimer_tools_cpp.SlipLinkRelaxationSolver](#pylimer_tools_cpp.SlipLinkRelaxationSolver)) → [pylimer_tools_cpp.MEHPSlipLinkSolverConfig](pylimer_tools_cpp.MEHPSlipLinkSolverConfig.html.md#pylimer_tools_cpp.MEHPSlipLinkSolverConfig)

#### set_config(self: [pylimer_tools_cpp.SlipLinkRelaxationSolver](#pylimer_tools_cpp.SlipLinkRelaxationSolver), config: [pylimer_tools_cpp.MEHPSlipLinkSolverConfig](pylimer_tools_cpp.MEHPSlipLinkSolverConfig.html.md#pylimer_tools_cpp.MEHPSlipLinkSolverConfig)) → [None](https://docs.python.org/3/builtins/constants.html#None)

#### solve(self: [pylimer_tools_cpp.MEHPSolver](pylimer_tools_cpp.MEHPSolver.html.md#pylimer_tools_cpp.MEHPSolver), net: [pylimer_tools_cpp.MEHPNetwork](pylimer_tools_cpp.MEHPNetwork.html.md#pylimer_tools_cpp.MEHPNetwork), u: numpy.typing.NDArray[numpy.float64], force_evaluator: [pylimer_tools_cpp.MEHPForceEvaluator](pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator), is_2d: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [pylimer_tools_cpp.MEHPSolveResult](pylimer_tools_cpp.MEHPSolveResult.html.md#pylimer_tools_cpp.MEHPSolveResult)

Solve for equilibrium link displacements on net starting from u.

* **Parameters:**
  **u** – Displacements (writeable, one-dimensional float64 array), updated in-place.
  If links are removed, the leading `3 * net.nr_of_links` entries are the
  displacements of the remaining links, and all others are set to NaN.
* **Raises:**
  * [**TypeError**](https://docs.python.org/3/builtins/exceptions.html#TypeError) – If `u` is not a float64 array
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If `u` is read-only or not one-dimensional
