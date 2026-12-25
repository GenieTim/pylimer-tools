# BatchedCorrelator

### *class* pylimer_tools_cpp.BatchedCorrelator(self: [pylimer_tools_cpp.BatchedCorrelator](#pylimer_tools_cpp.BatchedCorrelator), num_signals: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1, num_correlators: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 32, p: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 16, m: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2)

Bases: `pybind11_object`

Batched multi-tau scalar autocorrelator operating on `num_signals`
synchronized signals simultaneously.

Shares the exact same Ramirez/Likhtman multi-tau algorithm as
[`Correlator`](pylimer_tools_cpp.Correlator.html.md#pylimer_tools_cpp.Correlator), storing the signal index contiguously in memory for
SIMD vectorization and cache locality.

Construct a BatchedCorrelator for `num_signals` synchronized signals.

* **Parameters:**
  * **num_signals** – Number of synchronized scalar signals (default: 1)
  * **num_correlators** – Number of hierarchical correlator levels (default: 32)
  * **p** – Number of lag points per correlator level (default: 16)
  * **m** – Averaging factor between consecutive levels; `p` must be a
    multiple of `m` if `num_correlators > 1` (default: 2)

### Attributes Summary

| [`correlation`](#pylimer_tools_cpp.BatchedCorrelator.correlation)     | Correlation matrix of shape `(n_lags, num_signals)` at the lags in [`times`](#pylimer_tools_cpp.BatchedCorrelator.times).   |
|------------------------------------------------------------------|------------------------------------------------------------------------------------------------------------------------------|
| [`m`](#pylimer_tools_cpp.BatchedCorrelator.m)               | Averaging factor between consecutive levels.                                                                                 |
| [`means`](#pylimer_tools_cpp.BatchedCorrelator.means)           | Running sample mean per signal.                                                                                              |
| [`num_correlators`](#pylimer_tools_cpp.BatchedCorrelator.num_correlators) | Number of correlator levels configured.                                                                                      |
| [`num_samples`](#pylimer_tools_cpp.BatchedCorrelator.num_samples)     | Total number of samples added.                                                                                               |
| [`num_signals`](#pylimer_tools_cpp.BatchedCorrelator.num_signals)     | Number of synchronized signals configured.                                                                                   |
| [`p`](#pylimer_tools_cpp.BatchedCorrelator.p)               | Number of lag points per correlator level.                                                                                   |
| [`times`](#pylimer_tools_cpp.BatchedCorrelator.times)           | Lag times (in samples) populated so far.                                                                                     |

### Methods Summary

| [`add`](#pylimer_tools_cpp.BatchedCorrelator.add)(self, values)                            | Add a single synchronized observation vector of length `num_signals`.    |
|-----------------------------------------------------------------------------------------------|--------------------------------------------------------------------------|
| [`add_batch`](#pylimer_tools_cpp.BatchedCorrelator.add_batch)(self, values)                      | Add a batch of observations of shape `(n_steps, num_signals)`.           |
| [`evaluate`](#pylimer_tools_cpp.BatchedCorrelator.evaluate)(self[, subtract_squared_mean])      | Evaluate per-signal correlation functions from all data added so far.    |
| [`evaluate_mean`](#pylimer_tools_cpp.BatchedCorrelator.evaluate_mean)(self[, subtract_squared_mean]) | Evaluate the ensemble mean correlation across all signals at each lag.   |
| [`reset`](#pylimer_tools_cpp.BatchedCorrelator.reset)(self)                                  | Reset accumulated state while keeping the current correlator dimensions. |
| [`set_size`](#pylimer_tools_cpp.BatchedCorrelator.set_size)(self, num_signals[, ...])           | Reconfigure correlator dimensions and reset accumulated state.           |

### Attributes Documentation

#### correlation

Correlation matrix of shape `(n_lags, num_signals)` at the lags in [`times`](#pylimer_tools_cpp.BatchedCorrelator.times).

#### m

Averaging factor between consecutive levels.

#### means

Running sample mean per signal.

#### num_correlators

Number of correlator levels configured.

#### num_samples

Total number of samples added.

#### num_signals

Number of synchronized signals configured.

#### p

Number of lag points per correlator level.

#### times

Lag times (in samples) populated so far.

### Methods Documentation

#### add(self: [pylimer_tools_cpp.BatchedCorrelator](#pylimer_tools_cpp.BatchedCorrelator), values: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add a single synchronized observation vector of length `num_signals`.

* **Parameters:**
  **values** – 1D array of finite scalar observations

#### add_batch(self: [pylimer_tools_cpp.BatchedCorrelator](#pylimer_tools_cpp.BatchedCorrelator), values: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, n]', 'flags.c_contiguous']) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add a batch of observations of shape `(n_steps, num_signals)`.

C-contiguous float64 NumPy arrays are accepted without copying.

* **Parameters:**
  **values** – 2D array of finite observations

#### evaluate(self: [pylimer_tools_cpp.BatchedCorrelator](#pylimer_tools_cpp.BatchedCorrelator), subtract_squared_mean: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]'], [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, n]']]

Evaluate per-signal correlation functions from all data added so far.

* **Parameters:**
  **subtract_squared_mean** – If True, subtract each signal’s squared
  sample mean $\langle A_s \rangle^2$ from its curve.
* **Returns:**
  Tuple `(times, correlation)` where `correlation` has shape
  `(n_lags, num_signals)`

#### evaluate_mean(self: [pylimer_tools_cpp.BatchedCorrelator](#pylimer_tools_cpp.BatchedCorrelator), subtract_squared_mean: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]'], [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']]

Evaluate the ensemble mean correlation across all signals at each lag.

* **Parameters:**
  **subtract_squared_mean** – If True, subtract each signal’s squared
  sample mean $\langle A_s \rangle^2$ before averaging across
  signals.
* **Returns:**
  Tuple `(times, correlation)` of 1D arrays

#### reset(self: [pylimer_tools_cpp.BatchedCorrelator](#pylimer_tools_cpp.BatchedCorrelator)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Reset accumulated state while keeping the current correlator dimensions.

#### set_size(self: [pylimer_tools_cpp.BatchedCorrelator](#pylimer_tools_cpp.BatchedCorrelator), num_signals: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), num_correlators: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 32, p: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 16, m: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2) → [None](https://docs.python.org/3/builtins/constants.html#None)

Reconfigure correlator dimensions and reset accumulated state.

* **Parameters:**
  * **num_signals** – Number of synchronized scalar signals
  * **num_correlators** – Number of hierarchical correlator levels (default: 32)
  * **p** – Number of lag points per correlator level (default: 16)
  * **m** – Averaging factor between consecutive levels (default: 2)
