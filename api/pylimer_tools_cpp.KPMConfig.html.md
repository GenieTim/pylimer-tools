# KPMConfig

### *class* pylimer_tools_cpp.KPMConfig(self: [pylimer_tools_cpp.KPMConfig](#pylimer_tools_cpp.KPMConfig), num_moments: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1024, num_random_vectors: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 20, num_quadrature_points: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2048, batch_size: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 4, backend: [pylimer_tools_cpp.ComputeBackend](pylimer_tools_cpp.ComputeBackend.html.md#pylimer_tools_cpp.ComputeBackend) = ComputeBackend.AUTO, seed: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 42)

Bases: `pybind11_object`

Configuration for Kernel Polynomial Method (KPM) spectral approximation.

On Apple Silicon, Metal GPU acceleration provides a ~4x speedup over
12 CPU threads (M3 Pro) for networks with $N \ge 10^5$ nodes, while
the CPU is faster for small ones. The Metal kernels run in
`float32` precision (relative moment difference $\sim 10^{-6}$–$10^{-5}$,
well below stochastic trace estimation variance). With the default
`backend=ComputeBackend.AUTO`, CPU is selected automatically for smaller
networks and Metal for larger ones, see [`ComputeBackend`](pylimer_tools_cpp.ComputeBackend.html.md#pylimer_tools_cpp.ComputeBackend).
Use `ComputeBackend.METAL` to force Metal for any network size.

### Attributes Summary

| [`backend`](#pylimer_tools_cpp.KPMConfig.backend)               |    |
|------------------------------------------------------------------------|----|
| [`batch_size`](#pylimer_tools_cpp.KPMConfig.batch_size)            |    |
| [`num_moments`](#pylimer_tools_cpp.KPMConfig.num_moments)           |    |
| [`num_quadrature_points`](#pylimer_tools_cpp.KPMConfig.num_quadrature_points) |    |
| [`num_random_vectors`](#pylimer_tools_cpp.KPMConfig.num_random_vectors)    |    |
| [`seed`](#pylimer_tools_cpp.KPMConfig.seed)                  |    |

### Attributes Documentation

#### backend

#### batch_size

#### num_moments

#### num_quadrature_points

#### num_random_vectors

#### seed
