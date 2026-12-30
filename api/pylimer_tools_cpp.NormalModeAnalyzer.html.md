# NormalModeAnalyzer

### *class* pylimer_tools_cpp.NormalModeAnalyzer(self: [pylimer_tools_cpp.NormalModeAnalyzer](#pylimer_tools_cpp.NormalModeAnalyzer), spring_from: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], spring_to: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], weights: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)] = [], num_nodes: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0)

Bases: `pybind11_object`

Stateless graph Laplacian builder and normal mode solver.

Please cite Gusev and Bernhard [[GB24](../acknowledgements.html.md#id7)] if you use this method in your work.

Initialize the NormalModeAnalyzer from bond/spring edge lists.

* **Parameters:**
  * **spring_from** – Starting node indices for springs/bonds
  * **spring_to** – Ending node indices for springs/bonds
  * **weights** – Per-spring weights (empty defaults to unit weight 1.0)
  * **num_nodes** – Total number of nodes, to include isolated vertices (deduced if 0)

### Attributes Summary

| [`matrix`](#pylimer_tools_cpp.NormalModeAnalyzer.matrix)                   | Assembled sparse connectivity matrix.   |
|---------------------------------------------------------------------------|-----------------------------------------|
| [`num_connected_components`](#pylimer_tools_cpp.NormalModeAnalyzer.num_connected_components) | Number of connected components.         |
| [`size`](#pylimer_tools_cpp.NormalModeAnalyzer.size)                     | Dimension of the connectivity matrix.   |

### Methods Summary

| [`chebyshev_moments`](#pylimer_tools_cpp.NormalModeAnalyzer.chebyshev_moments)(self[, config])              | Compute Jackson-damped Chebyshev moments using KPM.                                  |
|-------------------------------------------------------------------------------------------------|--------------------------------------------------------------------------------------|
| [`density_of_states`](#pylimer_tools_cpp.NormalModeAnalyzer.density_of_states)(self, lambda_grid[, config]) | Compute continuous density of states (DOS) on lambda_grid using KPM.                 |
| [`from_matrix`](#pylimer_tools_cpp.NormalModeAnalyzer.from_matrix)(matrix)                            | Construct a NormalModeAnalyzer directly from a sparse Laplacian/connectivity matrix. |
| [`from_universe`](#pylimer_tools_cpp.NormalModeAnalyzer.from_universe)(universe[, entanglements])       | Construct a NormalModeAnalyzer from a Universe's atom-bond graph.                    |
| [`solve_approx`](#pylimer_tools_cpp.NormalModeAnalyzer.solve_approx)(\*args, \*\*kwargs)               | Overloaded function.                                                                 |
| [`solve_exact`](#pylimer_tools_cpp.NormalModeAnalyzer.solve_exact)(self[, solver, ...])               | Compute exact eigenvalues (and optionally eigenvectors).                             |

### Attributes Documentation

#### matrix

Assembled sparse connectivity matrix.

#### num_connected_components

Number of connected components. Each component whose rows sum to zero contributes one zero mode; pinned components have none.

#### size

Dimension of the connectivity matrix.

### Methods Documentation

#### chebyshev_moments(self: [pylimer_tools_cpp.NormalModeAnalyzer](#pylimer_tools_cpp.NormalModeAnalyzer), config: [pylimer_tools_cpp.KPMConfig](pylimer_tools_cpp.KPMConfig.html.md#pylimer_tools_cpp.KPMConfig) = KPMConfig()) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Compute Jackson-damped Chebyshev moments using KPM.

On Apple Silicon, Metal GPU acceleration provides a ~4x speedup over
12 CPU threads (M3 Pro) for networks with $N \ge 10^5$ nodes,
while the CPU is faster for small ones. It runs in `float32`
precision (relative moment difference $\sim 10^{-6}$–$10^{-5}$,
well below stochastic trace estimation variance). `ComputeBackend.AUTO`
automatically selects CPU for small and Metal for large networks, see
[`ComputeBackend`](pylimer_tools_cpp.ComputeBackend.html.md#pylimer_tools_cpp.ComputeBackend).

* **Parameters:**
  **config** – KPMConfig instance
* **Returns:**
  Vector of damped Chebyshev moments

#### density_of_states(self: [pylimer_tools_cpp.NormalModeAnalyzer](#pylimer_tools_cpp.NormalModeAnalyzer), lambda_grid: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]'], config: [pylimer_tools_cpp.KPMConfig](pylimer_tools_cpp.KPMConfig.html.md#pylimer_tools_cpp.KPMConfig) = KPMConfig()) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Compute continuous density of states (DOS) on lambda_grid using KPM.

* **Parameters:**
  * **lambda_grid** – Eigenvalue points at which to evaluate DOS
  * **config** – KPMConfig instance
* **Returns:**
  Density of states values on the grid

#### *static* from_matrix(matrix: [scipy.sparse.csc_matrix](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.csc_matrix.html#scipy.sparse.csc_matrix)[numpy.float64]) → [pylimer_tools_cpp.NormalModeAnalyzer](#pylimer_tools_cpp.NormalModeAnalyzer)

Construct a NormalModeAnalyzer directly from a sparse Laplacian/connectivity matrix.

* **Parameters:**
  **matrix** – Symmetric, finite sparse connectivity matrix. Rows need not sum to zero (e.g. for pinned nodes).
* **Returns:**
  NormalModeAnalyzer instance

#### *static* from_universe(universe: [pylimer_tools_cpp.Universe](pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), entanglements: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]] = []) → [pylimer_tools_cpp.NormalModeAnalyzer](#pylimer_tools_cpp.NormalModeAnalyzer)

Construct a NormalModeAnalyzer from a Universe’s atom-bond graph.

* **Parameters:**
  * **universe** – Universe instance, whose bonds are springs of unit weight
  * **entanglements** – Additional unit springs between pairs of atoms,
    given by atom IDs (not vertex indices), e.g.
    `AtomPairEntanglements.pairs_of_atoms`. The universe is not modified.
* **Returns:**
  NormalModeAnalyzer instance

#### solve_approx(\*args, \*\*kwargs)

Overloaded function.

1. solve_approx(self: pylimer_tools_cpp.NormalModeAnalyzer, config: None = None) -> pylimer_tools_cpp.NormalModeSpectrum
   > Compute an approximate normal mode spectrum using `HybridConfig()`.

   > Combines exact dense solves for small components (<= 64 nodes), exact
   > analytical solves for unit-weight chains and rings, exact `float64`
   > shift-invert deflation of the lowest modes on larger components, and
   > deflated SLQ for the remaining bulk spectrum. Above about
   > $2.7 \cdot 10^6$ nodes, fewer than the default number of low modes
   > are computed exactly, to limit the memory to a few GB.

   > Pass [`SLQConfig`](pylimer_tools_cpp.SLQConfig.html.md#pylimer_tools_cpp.SLQConfig) or [`KPMConfig`](pylimer_tools_cpp.KPMConfig.html.md#pylimer_tools_cpp.KPMConfig) explicitly when only the
   > bulk or high-frequency spectrum is needed (with pure SLQ, use
   > `ComputeBackend.CPU` if very slow modes must be resolved).
   > * **return:**
   >   NormalModeSpectrum instance
2. solve_approx(self: pylimer_tools_cpp.NormalModeAnalyzer, config: pylimer_tools_cpp.SLQConfig) -> pylimer_tools_cpp.NormalModeSpectrum
   > Compute an approximate normal mode spectrum using stochastic Lanczos
   > quadrature.
   > * **param config:**
   >   SLQConfig instance
   > * **return:**
   >   NormalModeSpectrum instance
3. solve_approx(self: pylimer_tools_cpp.NormalModeAnalyzer, config: pylimer_tools_cpp.HybridConfig) -> pylimer_tools_cpp.NormalModeSpectrum
   > Compute an approximate normal mode spectrum, combining exact slow modes
   > with a stochastic estimate of the remaining ones.
   > * **param config:**
   >   HybridConfig instance
   > * **return:**
   >   NormalModeSpectrum instance
4. solve_approx(self: pylimer_tools_cpp.NormalModeAnalyzer, config: pylimer_tools_cpp.KPMConfig) -> pylimer_tools_cpp.NormalModeSpectrum
   > Compute an approximate normal mode spectrum using the kernel polynomial
   > method.
   > * **param config:**
   >   KPMConfig instance
   > * **return:**
   >   NormalModeSpectrum instance

#### solve_exact(self: [pylimer_tools_cpp.NormalModeAnalyzer](#pylimer_tools_cpp.NormalModeAnalyzer), solver: [pylimer_tools_cpp.NormalModeSolver](pylimer_tools_cpp.NormalModeSolver.html.md#pylimer_tools_cpp.NormalModeSolver) = NormalModeSolver.AUTO, compute_eigenvectors: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, decompose_components: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True, num_modes: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [pylimer_tools_cpp.NormalModeSpectrum](pylimer_tools_cpp.NormalModeSpectrum.html.md#pylimer_tools_cpp.NormalModeSpectrum)

Compute exact eigenvalues (and optionally eigenvectors).

* **Parameters:**
  * **solver** – Solver algorithm (NormalModeSolver enum; default: NormalModeSolver.AUTO).
    For `num_modes < size` only `AUTO` and `AMG_LOBPCG` are possible; a full
    spectrum from `AMG_LOBPCG` is limited to 256 nodes per solved matrix; `CUDA`
    requires a build with CUDA. Impossible requests raise a `ValueError`.
  * **compute_eigenvectors** – Whether to also compute eigenvectors (default: False)
  * **decompose_components** – Whether to decompose into connected components (default: True). Ignored when `num_modes < size`.
  * **num_modes** – Optional number of smallest modes to compute via sparse eigensolver (Spectra or AMG-LOBPCG)
* **Returns:**
  NormalModeSpectrum instance
