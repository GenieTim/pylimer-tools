# Correlator

### *class* pylimer_tools_cpp.Correlator(self: [pylimer_tools_cpp.Correlator](#pylimer_tools_cpp.Correlator), num_correlators: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 32, p: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 16, m: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2)

Bases: `pybind11_object`

Multi-tau scalar autocorrelator computing $f(\tau) = \langle A(t) A(t + \tau) \rangle$.

Uses a hierarchy of coarse-grained shift registers (Likhtman/Ramirez multi-tau algorithm)
to evaluate time correlations across exponentially spanning lag times in O(1) amortized time per sample.

Construct a multi-tau scalar Correlator.

* **Parameters:**
  * **num_correlators** – Number of hierarchical correlator levels (default: 32)
  * **p** – Number of lag points per correlator level (default: 16)
  * **m** – Averaging factor between consecutive levels; `p` must be a
    multiple of `m` if `num_correlators > 1` (default: 2)

### Attributes Summary

| [`correlation`](#pylimer_tools_cpp.Correlator.correlation)     | Correlation $\langle A(t) A(t+\tau) \rangle$ at the lags in [`times`](#pylimer_tools_cpp.Correlator.times).   |
|------------------------------------------------------------------|-----------------------------------------------------------------------------------------------------------------------|
| [`m`](#pylimer_tools_cpp.Correlator.m)               | Averaging factor between consecutive levels.                                                                          |
| [`mean`](#pylimer_tools_cpp.Correlator.mean)            | Running sample mean.                                                                                                  |
| [`num_correlators`](#pylimer_tools_cpp.Correlator.num_correlators) | Number of correlator levels configured.                                                                               |
| [`num_samples`](#pylimer_tools_cpp.Correlator.num_samples)     | Total number of samples added.                                                                                        |
| [`p`](#pylimer_tools_cpp.Correlator.p)               | Number of lag points per correlator level.                                                                            |
| [`times`](#pylimer_tools_cpp.Correlator.times)           | Lag times (in samples) populated so far.                                                                              |

### Methods Summary

| [`add`](#pylimer_tools_cpp.Correlator.add)(self, value)                        | Add a scalar observation.                                                |
|------------------------------------------------------------------------------------------|--------------------------------------------------------------------------|
| [`add_batch`](#pylimer_tools_cpp.Correlator.add_batch)(self, values)                 | Add a 1D array of scalar observations.                                   |
| [`evaluate`](#pylimer_tools_cpp.Correlator.evaluate)(self[, subtract_squared_mean]) | Evaluate the correlation function from all data added so far.            |
| [`reset`](#pylimer_tools_cpp.Correlator.reset)(self)                             | Reset accumulated state while keeping the current correlator dimensions. |
| [`set_size`](#pylimer_tools_cpp.Correlator.set_size)(self[, num_correlators, p, m]) | Reconfigure correlator dimensions and reset accumulated state.           |

### Attributes Documentation

#### correlation

Correlation $\langle A(t) A(t+\tau) \rangle$ at the lags in [`times`](#pylimer_tools_cpp.Correlator.times).

#### m

Averaging factor between consecutive levels.

#### mean

Running sample mean.

#### num_correlators

Number of correlator levels configured.

#### num_samples

Total number of samples added.

#### p

Number of lag points per correlator level.

#### times

Lag times (in samples) populated so far.

### Methods Documentation

#### add(self: [pylimer_tools_cpp.Correlator](#pylimer_tools_cpp.Correlator), value: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add a scalar observation.

* **Parameters:**
  **value** – Finite scalar observation

#### add_batch(self: [pylimer_tools_cpp.Correlator](#pylimer_tools_cpp.Correlator), values: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add a 1D array of scalar observations.

* **Parameters:**
  **values** – 1D array of finite scalar observations

#### evaluate(self: [pylimer_tools_cpp.Correlator](#pylimer_tools_cpp.Correlator), subtract_squared_mean: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]'], [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']]

Evaluate the correlation function from all data added so far.

* **Parameters:**
  **subtract_squared_mean** – If True, subtract the squared sample mean
  $\langle A \rangle^2$ from every value. This does not
  normalize the result by its value at lag zero.
* **Returns:**
  Tuple `(times, correlation)` of arrays covering all
  populated lag times

#### reset(self: [pylimer_tools_cpp.Correlator](#pylimer_tools_cpp.Correlator)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Reset accumulated state while keeping the current correlator dimensions.

#### set_size(self: [pylimer_tools_cpp.Correlator](#pylimer_tools_cpp.Correlator), num_correlators: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 32, p: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 16, m: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2) → [None](https://docs.python.org/3/builtins/constants.html#None)

Reconfigure correlator dimensions and reset accumulated state.

* **Parameters:**
  * **num_correlators** – Number of hierarchical correlator levels (default: 32)
  * **p** – Number of lag points per correlator level (default: 16)
  * **m** – Averaging factor between consecutive levels (default: 2)
