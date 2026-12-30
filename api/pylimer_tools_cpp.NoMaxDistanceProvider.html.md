# NoMaxDistanceProvider

### *class* pylimer_tools_cpp.NoMaxDistanceProvider(self: [pylimer_tools_cpp.NoMaxDistanceProvider](#pylimer_tools_cpp.NoMaxDistanceProvider))

Bases: [`MaxDistanceProvider`](pylimer_tools_cpp.MaxDistanceProvider.html.md#pylimer_tools_cpp.MaxDistanceProvider)

For MC generation, to disable the neighbour list usage.

Every partner search then evaluates all candidates, i.e., linking scales quadratically
with the number of strands.

### Methods Summary

| [`get_max_distance`](#pylimer_tools_cpp.NoMaxDistanceProvider.get_max_distance)(self, N[, c_infinity])   | Get the maximum distance for a given N (always returns -1 to disable).   |
|--------------------------------------------------------------------------------------------|--------------------------------------------------------------------------|

### Methods Documentation

#### get_max_distance(self: [pylimer_tools_cpp.NoMaxDistanceProvider](#pylimer_tools_cpp.NoMaxDistanceProvider), N: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), c_infinity: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the maximum distance for a given N (always returns -1 to disable).

* **Parameters:**
  * **N** – Number of segments (ignored).
  * **c_infinity** – Characteristic ratio $C_{\infty}$ (ignored, default: 1.0).
* **Returns:**
  Always returns -1 to disable maximum distance checks.
