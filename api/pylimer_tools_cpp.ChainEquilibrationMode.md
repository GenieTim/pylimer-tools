# ChainEquilibrationMode

### *class* pylimer_tools_cpp.ChainEquilibrationMode(\*values)

Bases: [`Enum`](https://docs.python.org/3/library/enum.html#enum.Enum)

Algorithm used to sample or equilibrate internal bead positions of chains.

`METROPOLIS_MC` equilibrates a random walk with the configured number of Monte Carlo steps.
`EXACT_GAUSSIAN` samples a Gaussian chain directly. It uses the mean squared bead
distance only: the mean bead distance and the number of steps are ignored.

### Attributes Summary

| [`EXACT_GAUSSIAN`](#pylimer_tools_cpp.ChainEquilibrationMode.EXACT_GAUSSIAN)   |    |
|-------------------------------------------------------------------|----|
| [`METROPOLIS_MC`](#pylimer_tools_cpp.ChainEquilibrationMode.METROPOLIS_MC)    |    |

### Attributes Documentation

#### EXACT_GAUSSIAN *= 1*

#### METROPOLIS_MC *= 0*
