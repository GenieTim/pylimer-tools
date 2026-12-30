# NormalModeSpectrum

### *class* pylimer_tools_cpp.NormalModeSpectrum(self: [pylimer_tools_cpp.NormalModeSpectrum](#pylimer_tools_cpp.NormalModeSpectrum), eigenvalues: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[m, 1]'], weights: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[m, 1]'] | [None](https://docs.python.org/3/builtins/constants.html#None) = None, eigenvectors: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[m, n]'] | [None](https://docs.python.org/3/builtins/constants.html#None) = None, is_complete: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True, zero_tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) | [None](https://docs.python.org/3/builtins/constants.html#None) = None)

Bases: `pybind11_object`

Immutable normal mode spectrum and viscoelastic observable evaluator.

Represents any discrete or quadrature-weighted spectrum $\{(\lambda_i, w_i)\}$.

The observables are reduced Rouse sums over the modes with
$\lambda_i > 0$. With $\lambda_i$ the eigenvalues of the
connectivity matrix in units of the spring constant $K$, and
$\zeta$ the friction coefficient per node, time and angular frequency
are measured in units of $\tau_0 = \zeta / K$ and $1/\tau_0$:

$$
G(t) &= \sum_i w_i e^{-2 \lambda_i t} \\
G'(\omega) &= \sum_i w_i \frac{x_i^2}{1 + x_i^2}, \quad
G''(\omega) = \sum_i w_i \frac{x_i}{1 + x_i^2}, \quad
x_i = \frac{\omega}{2 \lambda_i}
$$

Multiply by $k_B T / V$ ($V$: system volume) for a modulus in
physical units. These sums only contain the relaxation of fluctuations, so
$G'(\omega \to 0) \to 0$ even for a percolated network. The
equilibrium modulus $G_{eq}$ (e.g. from
[`MEHPSimulator`](pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator)) has to be added:

$$
G'_{total}(\omega) = G_{eq} + \frac{k_B T}{V} G'(\omega \tau_0)
$$

Approximate (SLQ, Hybrid, KPM) spectra contain the non-zero modes only,
and their weights sum to the number of these modes.

Construct a NormalModeSpectrum from eigenvalues and optional weights/eigenvectors.

* **Parameters:**
  * **eigenvalues** – 1D array of eigenvalues
  * **weights** – Optional 1D array of quadrature weights (defaults to all 1.0)
  * **eigenvectors** – Optional 2D array of eigenvectors (columns correspond to modes)
  * **is_complete** – Whether this spectrum covers all modes of the system
  * **zero_tolerance** – Optional tolerance below which eigenvalues are clamped to zero
    (defaults to `1e-12 * max_i(|lambda_i|)`, or `1e-12` if all are zero)

### Attributes Summary

| [`eigenvalues`](#pylimer_tools_cpp.NormalModeSpectrum.eigenvalues)    | Eigenvalues of the spectrum.                                      |
|-----------------------------------------------------------------|-------------------------------------------------------------------|
| [`eigenvectors`](#pylimer_tools_cpp.NormalModeSpectrum.eigenvectors)   | Eigenvectors matrix (columns are modes), or None if not computed. |
| [`is_complete`](#pylimer_tools_cpp.NormalModeSpectrum.is_complete)    | Whether this spectrum is complete.                                |
| [`num_modes`](#pylimer_tools_cpp.NormalModeSpectrum.num_modes)      | Number of modes/quadrature nodes in the spectrum.                 |
| [`num_zero_modes`](#pylimer_tools_cpp.NormalModeSpectrum.num_zero_modes) | Number of zero modes in the spectrum.                             |
| [`weights`](#pylimer_tools_cpp.NormalModeSpectrum.weights)        | Quadrature weights of the spectrum.                               |

### Methods Summary

| [`loss_modulus`](#pylimer_tools_cpp.NormalModeSpectrum.loss_modulus)(self, omega)       | Evaluate the loss modulus $G''(\omega)$ (without prefactor).                        |
|----------------------------------------------------------------------------------|-------------------------------------------------------------------------------------|
| [`moduli`](#pylimer_tools_cpp.NormalModeSpectrum.moduli)(self, omega)             | Evaluate both storage and loss moduli $(G'(\omega), G''(\omega))$ in a single pass. |
| [`storage_modulus`](#pylimer_tools_cpp.NormalModeSpectrum.storage_modulus)(self, omega)    | Evaluate the storage modulus $G'(\omega)$ (without prefactor).                      |
| [`stress_autocorrelation`](#pylimer_tools_cpp.NormalModeSpectrum.stress_autocorrelation)(self, t) | Evaluate stress autocorrelation $G(t)$ (reduced units, see class).                  |

### Attributes Documentation

#### eigenvalues

Eigenvalues of the spectrum.

#### eigenvectors

Eigenvectors matrix (columns are modes), or None if not computed.

#### is_complete

Whether this spectrum is complete.

#### num_modes

Number of modes/quadrature nodes in the spectrum.

#### num_zero_modes

Number of zero modes in the spectrum.

#### weights

Quadrature weights of the spectrum.

### Methods Documentation

#### loss_modulus(self: [pylimer_tools_cpp.NormalModeSpectrum](#pylimer_tools_cpp.NormalModeSpectrum), omega: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Evaluate the loss modulus $G''(\omega)$ (without prefactor).

* **Parameters:**
  **omega** – Angular frequencies
* **Returns:**
  Loss modulus values

#### moduli(self: [pylimer_tools_cpp.NormalModeSpectrum](#pylimer_tools_cpp.NormalModeSpectrum), omega: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']) → [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]'], [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']]

Evaluate both storage and loss moduli $(G'(\omega), G''(\omega))$
in a single pass.

* **Parameters:**
  **omega** – Angular frequencies
* **Returns:**
  Tuple of (storage_modulus, loss_modulus)

#### storage_modulus(self: [pylimer_tools_cpp.NormalModeSpectrum](#pylimer_tools_cpp.NormalModeSpectrum), omega: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Evaluate the storage modulus $G'(\omega)$ (without prefactor).

* **Parameters:**
  **omega** – Angular frequencies
* **Returns:**
  Storage modulus values

#### stress_autocorrelation(self: [pylimer_tools_cpp.NormalModeSpectrum](#pylimer_tools_cpp.NormalModeSpectrum), t: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Evaluate stress autocorrelation $G(t)$ (reduced units, see class).

* **Parameters:**
  **t** – Time points at which to evaluate
* **Returns:**
  Stress autocorrelation values
