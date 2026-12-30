# ComputeBackend

### *class* pylimer_tools_cpp.ComputeBackend(\*values)

Bases: [`Enum`](https://docs.python.org/3/library/enum.html#enum.Enum)

Hardware compute backend for approximate spectral methods.

`AUTO` runs KPM, SLQ and the SLQ part of the Hybrid method on Metal for
large networks, if available: from $N = 10000$ nodes with 12 or more
CPU threads, down to $N = 3000$ with up to 3. `METAL` raises a `ValueError`
if Metal is not available. The Metal kernels work in `float32`: SLQ does
not resolve eigenvalues below about $10^{-6}$ times the largest
diagonal entry (e.g. the slowest modes of strands of more than ~1000 beads);
use `CPU` for those.

For KPM on Apple Silicon, `ComputeBackend.METAL` enables GPU acceleration
in `float32` precision (relative moment difference $\sim 10^{-6}$–$10^{-5}$,
well below stochastic trace estimation variance). On an M3 Pro, the speedup
over 12 CPU threads is ~2.5x for $N = 3 \cdot 10^4$ and ~4x for
$N \ge 10^5$ nodes, while the CPU is faster for small networks.

### Attributes Summary

| [`AUTO`](#pylimer_tools_cpp.ComputeBackend.AUTO)   |    |
|---------------------------------------------------------|----|
| [`CPU`](#pylimer_tools_cpp.ComputeBackend.CPU)    |    |
| [`METAL`](#pylimer_tools_cpp.ComputeBackend.METAL)  |    |

### Attributes Documentation

#### AUTO *= 0*

#### CPU *= 1*

#### METAL *= 2*
