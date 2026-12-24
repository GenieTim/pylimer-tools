# ComputeBackend

### *class* pylimer_tools_cpp.ComputeBackend(\*values)

Bases: [`Enum`](https://docs.python.org/3/library/enum.html#enum.Enum)

Hardware compute backend for approximate spectral methods.

`AUTO` runs KPM, SLQ and the SLQ part of the Hybrid method on Metal for
$N \ge 3000$ nodes, if available. `METAL` raises a `ValueError`
if Metal is not available. The Metal kernels work in `float32`: SLQ does
not resolve eigenvalues below about $10^{-6}$ times the largest
diagonal entry (e.g. the slowest modes of strands of more than ~1000 beads);
use `CPU` for those.

For KPM on Apple Silicon, `ComputeBackend.METAL` enables GPU acceleration
in `float32` precision (relative moment difference $\sim 10^{-6}$–$10^{-5}$,
well below stochastic trace estimation variance), yielding a ~2x–6x speedup
over multi-threaded CPU for networks with $N \gtrsim 3000$ nodes
(especially with `batch_size=4` or `8`). `ComputeBackend.AUTO`
automatically selects CPU for smaller networks ($N < 3000$) and Metal
for larger ones ($N \ge 3000$).

### Attributes Summary

| [`AUTO`](#pylimer_tools_cpp.ComputeBackend.AUTO)   |    |
|---------------------------------------------------------|----|
| [`CPU`](#pylimer_tools_cpp.ComputeBackend.CPU)    |    |
| [`METAL`](#pylimer_tools_cpp.ComputeBackend.METAL)  |    |

### Attributes Documentation

#### AUTO *= 0*

#### CPU *= 1*

#### METAL *= 2*
