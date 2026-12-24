#!/usr/bin/env python
"""
Multi-Tau Autocorrelation
=========================

:class:`~pylimer_tools_cpp.Correlator` computes the autocorrelation function
:math:`\\langle A(t) A(t + \\tau) \\rangle` of a scalar signal while it is being
produced, without storing the signal. Its lag times are spaced roughly
logarithmically, which suits e.g. stress relaxation over many decades.
"""

import matplotlib.pyplot as plt
import numpy as np

from pylimer_tools_cpp import Correlator

# An Ornstein-Uhlenbeck process has the autocorrelation exp(-tau / tau_0)
tau_0 = 200.0
decay = np.exp(-1.0 / tau_0)
rng = np.random.default_rng(42)
noise = rng.normal(scale=np.sqrt(1.0 - decay**2), size=500_000)

signal = np.empty_like(noise)
value = 0.0
for i, kick in enumerate(noise):
    value = decay * value + kick
    signal[i] = value

# %%
# Data can be added one value at a time or in batches; the results can be
# queried at any point in between.
correlator = Correlator()
for batch in np.array_split(signal, 10):
    correlator.add_batch(batch)

# subtracting the squared mean yields the autocovariance
lag_times, autocovariance = correlator.evaluate(subtract_squared_mean=True)

# %%
# Compare with the analytical result
shown = (lag_times > 0) & (lag_times < 10 * tau_0)

plt.figure(figsize=(6, 4))
plt.semilogx(lag_times[shown], autocovariance[shown], "o", label="Correlator")
plt.semilogx(
    lag_times[shown],
    np.exp(-lag_times[shown] / tau_0),
    label=r"$e^{-\tau / \tau_0}$",
)
plt.xlabel(r"Lag time $\tau$")
plt.ylabel("Autocovariance")
plt.legend()
plt.tight_layout()
plt.show()
