# MEHPLinearSolverConfig

### *class* pylimer_tools_cpp.MEHPLinearSolverConfig(self: [pylimer_tools_cpp.MEHPLinearSolverConfig](#pylimer_tools_cpp.MEHPLinearSolverConfig), solver: [pylimer_tools_cpp.SLESolver](pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver) = SLESolver.DEFAULT, simplification_mode: [pylimer_tools_cpp.StructureSimplificationMode](pylimer_tools_cpp.StructureSimplificationMode.html.md#pylimer_tools_cpp.StructureSimplificationMode) = StructureSimplificationMode.NO_SIMPLIFICATION, `*`, inactive_removal_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1e-06, residual_reduction: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1e-09, max_iterations: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 50000, spring_breaking_length: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1.0, in_place_rebuild_threshold: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.15, cg_fallback_max_iterations: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 20000, gradient_descent_learning_rate: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.01, slip_mode: [pylimer_tools_cpp.SlipMode](pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode) = SlipMode.FIXED, auto_amg_min_nr_of_links: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 300000, non_convergence_behaviour: [pylimer_tools_cpp.NonConvergenceBehaviour](pylimer_tools_cpp.NonConvergenceBehaviour.html.md#pylimer_tools_cpp.NonConvergenceBehaviour) = NonConvergenceBehaviour.THROW)

Bases: `pybind11_object`

Configuration for the sparse linear-system MEHP equilibrium solver.

When selecting `solver=SLESolver.METAL_CG` on Apple Silicon, GPU acceleration is beneficial for large 3D polymer networks (N_links >= 15,000-30,000) at moderate tolerances (`residual_reduction >= 1e-6`), offering ~1.4x-3.3x speedup over CPU `CONJUGATE_GRADIENT` via float32 3D-block Jacobi-preconditioned CG. For smaller networks or tighter tolerances (`< 1e-6`), prefer CPU `CONJUGATE_GRADIENT` (or `ACCELERATE_LDLT` on small/medium networks); `METAL_CG` automatically polishes in CPU float64 when the float32 residual floor is insufficient.

### Attributes Summary

| [`auto_amg_min_nr_of_links`](#pylimer_tools_cpp.MEHPLinearSolverConfig.auto_amg_min_nr_of_links)       | With `solver` `DEFAULT` or `AUTO`, networks with at least this many links are solved with `AMG_PCG`, smaller ones with `CONJUGATE_GRADIENT`.   |
|---------------------------------------------------------------------------------|------------------------------------------------------------------------------------------------------------------------------------------------|
| [`cg_fallback_max_iterations`](#pylimer_tools_cpp.MEHPLinearSolverConfig.cg_fallback_max_iterations)     |                                                                                                                                                |
| [`gradient_descent_learning_rate`](#pylimer_tools_cpp.MEHPLinearSolverConfig.gradient_descent_learning_rate) |                                                                                                                                                |
| [`in_place_rebuild_threshold`](#pylimer_tools_cpp.MEHPLinearSolverConfig.in_place_rebuild_threshold)     |                                                                                                                                                |
| [`inactive_removal_cutoff`](#pylimer_tools_cpp.MEHPLinearSolverConfig.inactive_removal_cutoff)        |                                                                                                                                                |
| [`max_iterations`](#pylimer_tools_cpp.MEHPLinearSolverConfig.max_iterations)                 |                                                                                                                                                |
| [`non_convergence_behaviour`](#pylimer_tools_cpp.MEHPLinearSolverConfig.non_convergence_behaviour)      |                                                                                                                                                |
| [`residual_reduction`](#pylimer_tools_cpp.MEHPLinearSolverConfig.residual_reduction)             |                                                                                                                                                |
| [`simplification_mode`](#pylimer_tools_cpp.MEHPLinearSolverConfig.simplification_mode)            |                                                                                                                                                |
| [`slip_mode`](#pylimer_tools_cpp.MEHPLinearSolverConfig.slip_mode)                      |                                                                                                                                                |
| [`solver`](#pylimer_tools_cpp.MEHPLinearSolverConfig.solver)                         |                                                                                                                                                |
| [`spring_breaking_length`](#pylimer_tools_cpp.MEHPLinearSolverConfig.spring_breaking_length)         |                                                                                                                                                |

### Attributes Documentation

#### auto_amg_min_nr_of_links

With `solver` `DEFAULT` or `AUTO`, networks with at least this many links are solved with `AMG_PCG`, smaller ones with `CONJUGATE_GRADIENT`.

#### cg_fallback_max_iterations

#### gradient_descent_learning_rate

#### in_place_rebuild_threshold

#### inactive_removal_cutoff

#### max_iterations

#### non_convergence_behaviour

#### residual_reduction

#### simplification_mode

#### slip_mode

#### solver

#### spring_breaking_length
