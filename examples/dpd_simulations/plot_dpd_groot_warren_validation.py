"""
DPD Fundamentals: Reproducing Groot & Warren (1997)
===================================================

This example checks the core DPD force field and integrator of
:class:`~pylimer_tools_cpp.DPDSimulator` against three results of
:cite:t:`groot_dissipative_1997`:

1. **Temperature control**: the measured :math:`k_B T` rises above the target
   with the time step :math:`\\Delta t`, much less so for the modified velocity-Verlet
   parameter :math:`\\lambda = 0.65` than for :math:`\\lambda = 0.5` (their Fig. 1).
2. **Equation of state**: for :math:`\\rho \\gtrsim 3`, the excess pressure from the
   conservative forces approaches :math:`p - \\rho k_B T = \\alpha a \\rho^2` with
   :math:`\\alpha \\approx 0.101` (their Eq. 16 and Fig. 4).
3. **Flory–Huggins mapping**: per-type repulsions
   :math:`a_{AB} = a_{AA} + \\chi / 0.286` (their Eq. 24 for single beads at
   :math:`\\rho = 3`) make an A/B fluid demix once :math:`\\chi` is large enough.

See :ref:`dpd_reference_procedures` for how the simulator maps to the
procedures of other reference papers.
"""

from pathlib import Path
import tempfile

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree

from pylimer_tools_cpp import (
    ComputedDoubleValues,
    ComputedIntValues,
    DPDSimulator,
    MCUniverseGenerator,
    OutputConfiguration,
    PairVirialContribution,
    Universe,
)


def make_fluid(rho: float, box_length: float, seed: int, n_types: int = 1) -> Universe:
    """Place single DPD beads (equal numbers of each type) randomly in a cubic box."""
    generator = MCUniverseGenerator(box_length, box_length, box_length)
    generator.set_seed(seed)
    n_per_type = int(round(rho * box_length**3 / n_types))
    for atom_type in range(1, n_types + 1):
        generator.add_solvent_chains(n_per_type, 1, solvent_atom_type=atom_type)
    return generator.get_universe()


def run_and_average(sim: DPDSimulator, n_steps: int) -> tuple[float, float]:
    """Run ``n_steps`` steps and return the mean temperature and pressure."""
    with tempfile.TemporaryDirectory() as tmpdir:
        output_path = Path(tmpdir) / "thermo.txt"
        config = OutputConfiguration()
        config.int_values = [ComputedIntValues.STEP]
        config.double_values = [
            ComputedDoubleValues.TEMPERATURE,
            ComputedDoubleValues.PRESSURE,
        ]
        config.output_every = 5
        config.filename = str(output_path)
        sim.config_step_output([config])
        sim.run_simulation(n_steps)
        sim.config_step_output([])
        values = np.loadtxt(output_path, skiprows=1, ndmin=2)
    return float(np.mean(values[:, 1])), float(np.mean(values[:, 2]))


# %%
# 1. Temperature control
# ----------------------
#
# A pure DPD fluid at :math:`\rho = 4`, as in their Fig. 1, with the default :math:`a = 25`,
# :math:`\sigma = 3` (and hence :math:`\gamma = 4.5`), equilibrated before
# averaging. The target temperature is :math:`k_B T = \sigma^2 / (2\gamma) = 1`.

time_steps = [0.02, 0.04, 0.06, 0.08]
measured_kbt = {}
for lam in (0.5, 0.65):
    measured_kbt[lam] = []
    for dt in time_steps:
        sim = DPDSimulator(make_fluid(4.0, 6.0, seed=1), seed="gw_temperature")
        sim.config_lambda(lam)
        sim.config_time_step(dt)
        sim.run_simulation(300)
        kbt, _ = run_and_average(sim, 1000)
        measured_kbt[lam].append(kbt)

fig, ax = plt.subplots(figsize=(6, 4))
for lam, values in measured_kbt.items():
    ax.plot(time_steps, values, "o-", label=rf"$\lambda = {lam}$")
ax.axhline(1.0, color="gray", linestyle="--", label="target")
ax.set_xlabel(r"time step $\Delta t$")
ax.set_ylabel(r"measured $k_B T$")
ax.set_title("Temperature control (cf. Groot & Warren 1997, Fig. 1)")
ax.legend()
plt.tight_layout()
plt.show()

# %%
# 2. Equation of state
# --------------------
#
# Groot & Warren evaluate the pressure from the conservative forces only, which
# :meth:`~pylimer_tools_cpp.DPDSimulator.config_pair_virial_contribution` enables.
# The excess pressure divided by :math:`a \rho^2` then approaches
# :math:`\alpha \approx 0.101` for dense fluids. As for all their results other than the
# temperature control, we use :math:`\lambda = 0.5` and :math:`\Delta t = 0.04`.

densities = [2.0, 3.0, 4.0, 5.0, 6.0]
repulsion = 15.0
alpha_eff = []
for rho in densities:
    sim = DPDSimulator(make_fluid(rho, 5.0, seed=2), seed="gw_eos")
    sim.config_a(repulsion)
    sim.config_lambda(0.5)
    sim.config_time_step(0.04)
    sim.config_pair_virial_contribution(PairVirialContribution.CONSERVATIVE_ONLY)
    sim.run_simulation(300)
    kbt, pressure = run_and_average(sim, 1000)
    alpha_eff.append((pressure - rho * kbt) / (repulsion * rho**2))

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(densities, alpha_eff, "o-", label="DPDSimulator")
ax.axhline(0.101, color="gray", linestyle="--", label=r"$\alpha = 0.101$ (Eq. 16)")
ax.set_xlabel(r"density $\rho$")
ax.set_ylabel(r"$(p - \rho k_B T) / (a \rho^2)$")
ax.set_title("Equation of state (cf. Groot & Warren 1997, Fig. 4)")
ax.legend()
plt.tight_layout()
plt.show()

# %%
# 3. Demixing of an A/B fluid
# ---------------------------
#
# Half of the beads are of type 1 (A), half of type 2 (B).
# :meth:`~pylimer_tools_cpp.DPDSimulator.config_pair_a` raises the A–B
# repulsion by :math:`\chi / 0.286 \approx 3.50 \chi` (for chains, Groot & Warren find
# :math:`3.27 \chi` instead). The critical point is at :math:`\chi = 2` in mean-field
# theory; they obtain about 2.4 for single beads. Below it, the fraction of unlike
# neighbours stays near the random-mixing value of 1/2; above it, A and B separate
# and the fraction drops.


def unlike_neighbour_fraction(
    sim: DPDSimulator, types: np.ndarray, box_length: float
) -> float:
    """Fraction of bead pairs closer than r_c = 1 that have different types."""
    coordinates = np.mod(sim.get_coordinates().reshape(-1, 3), box_length)
    tree = cKDTree(coordinates, boxsize=box_length)
    pairs = tree.query_pairs(1.0, output_type="ndarray")
    return float(np.mean(types[pairs[:, 0]] != types[pairs[:, 1]]))


box_length = 8.0
chi_values = [0.0, 1.0, 4.0]
n_blocks, steps_per_block = 15, 200
fig, ax = plt.subplots(figsize=(6, 4))
for chi in chi_values:
    universe = make_fluid(3.0, box_length, seed=3, n_types=2)
    types = np.array(universe.get_atom_types())
    sim = DPDSimulator(universe, crosslinker_type=99, seed="gw_mixture")
    sim.config_lambda(0.5)
    sim.config_time_step(0.04)
    sim.config_a(25.0)
    sim.config_pair_a(1, 2, 25.0 + chi / 0.286)
    fractions = [unlike_neighbour_fraction(sim, types, box_length)]
    for _ in range(n_blocks):
        sim.run_simulation(steps_per_block)
        fractions.append(unlike_neighbour_fraction(sim, types, box_length))
    steps = np.arange(n_blocks + 1) * steps_per_block
    ax.plot(steps * 0.04, fractions, label=rf"$\chi = {chi:g}$")
ax.set_xlabel(r"time $t$ [DPD units]")
ax.set_ylabel("fraction of unlike neighbours")
ax.set_title(r"A/B demixing with $a_{AB} = 25 + \chi / 0.286$")
ax.legend()
plt.tight_layout()
plt.show()
