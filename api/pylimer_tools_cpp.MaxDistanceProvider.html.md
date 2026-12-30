# MaxDistanceProvider

### *class* pylimer_tools_cpp.MaxDistanceProvider

Bases: `pybind11_object`

A generic implementation of a class, that shall provide a maximum distance for the MC sampling.
Pass an instance to [`config_max_distance_provider()`](pylimer_tools_cpp.MCUniverseGenerator.html.md#pylimer_tools_cpp.MCUniverseGenerator.config_max_distance_provider).

### Methods Summary

| [`get_max_distance`](#pylimer_tools_cpp.MaxDistanceProvider.get_max_distance)(self, N[, c_infinity])   | Get the maximum distance for a given N and characteristic ratio $C_{\infty}$.   |
|--------------------------------------------------------------------------------------------|---------------------------------------------------------------------------------|

### Methods Documentation

#### get_max_distance(self: [pylimer_tools_cpp.MaxDistanceProvider](#pylimer_tools_cpp.MaxDistanceProvider), N: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), c_infinity: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the maximum distance for a given N and characteristic ratio $C_{\infty}$.

* **Parameters:**
  * **N** – Number of segments.
  * **c_infinity** – Characteristic ratio $C_{\infty}$ (default: 1.0).
* **Returns:**
  Maximum distance for sampling.
