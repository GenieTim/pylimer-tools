"""
Uncrossable DPD Chains: Reproducing Nikunen et al. (2007)
=========================================================

Soft DPD beads let polymer chains pass through each other, so a plain DPD melt
shows Rouse instead of reptation dynamics. :cite:t:`nikunen_reptational_2007`
prevent chain crossing without slip-springs or extra potentials: they make the
bead repulsion :math:`a` large and the bonds stiff (:math:`k = 2a`) with a rest
length :math:`\\ell = 0.95`, such that the longest bond is shorter than
:math:`\\sqrt{2}` times the closest approach of two non-bonded beads
(their Eq. 5). Then two bonds cannot cut through each other. This holds for
:math:`a \\geq 100`. Chains with :math:`a = 50` still cross, and follow Rouse dynamics; the
paper uses them for comparison.

This example sets up their melt (:math:`\\rho = 1`, :math:`N = 32`,
:math:`\\sigma = 3`, :math:`\\gamma = 4.5`) with
:meth:`~pylimer_tools_cpp.DPDSimulator.config_bond_rest_length` and compares
the bond-length statistics with the values reported in the paper.

Like the paper, it uses the DPD-VV integrator and Gaussian random numbers, see
:ref:`dpd_reference_procedures`.
"""

import matplotlib.pyplot as plt
import numpy as np

from pylimer_tools_cpp import (
    DPDIntegrator,
    DPDSimulator,
    MCUniverseGenerator,
    RandomForceDistribution,
)

# %%
# Parameters
# ----------
#
# Table I of the paper pairs each repulsion with a time step; the mean bond
# lengths are their reported values for :math:`N = 32`.

parameter_sets = {50.0: 0.03, 100.0: 0.02}
paper_mean_bond_length = {50.0: 0.977, 100.0: 0.968}
n_chains, n_beads, density = 40, 32, 1.0
n_equilibration, n_snapshots, steps_between = 2000, 20, 100
box_length = (n_chains * n_beads / density) ** (1.0 / 3.0)


def build_melt(seed: int):
    """Random-walk chains at the paper's bond length and density."""
    generator = MCUniverseGenerator(box_length, box_length, box_length)
    generator.set_seed(seed)
    generator.set_bead_distance(0.95)
    generator.add_solvent_chains(n_chains, n_beads, 1)
    return generator.get_universe()


def sample(a: float, dt: float, rest_length: float) -> np.ndarray:
    """Equilibrate, then collect the bond lengths of several snapshots."""
    sim = DPDSimulator(build_melt(seed=7), crosslinker_type=2, seed="nikunen")
    sim.config_a(a)
    sim.config_sigma(3.0)  # also sets gamma = 4.5
    sim.config_spring_constant(2.0 * a)
    sim.config_bond_rest_length(rest_length)
    sim.config_integrator(DPDIntegrator.DPD_VV)
    sim.config_random_force_distribution(RandomForceDistribution.GAUSSIAN)
    sim.config_time_step(dt)
    sim.run_simulation(n_equilibration)
    bond_lengths = []
    for _ in range(n_snapshots):
        sim.run_simulation(steps_between)
        bond_lengths.append(np.asarray(sim.get_bond_lengths()))
    return np.concatenate(bond_lengths)


results = {
    (a, r0): sample(a, dt, r0) for a, dt in parameter_sets.items() for r0 in (0.0, 0.95)
}

# %%
# Bond-length distributions
# -------------------------
#
# With :math:`\ell = 0.95`, the mean bond length and its spread match the paper
# (:math:`0.977 \pm 0.092` for :math:`a = 50` and :math:`0.968 \pm 0.064` for
# :math:`a = 100`). Without a rest length, the stiff springs instead pull the
# bonds to below one half, where the bead repulsion balances them, which is a
# different model altogether.

fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, a in zip(axes, parameter_sets):
    for r0 in (0.0, 0.95):
        lengths = results[(a, r0)]
        ax.hist(
            lengths,
            bins=60,
            density=True,
            alpha=0.6,
            label=rf"$\ell = {r0}$: $\langle b \rangle = {np.mean(lengths):.3f}$",
        )
    ax.axvline(
        paper_mean_bond_length[a],
        color="k",
        linestyle="--",
        label=rf"paper: $\langle b \rangle = {paper_mean_bond_length[a]}$",
    )
    ax.set_title(rf"$a = {a:g}$, $k = {2 * a:g}$")
    ax.set_xlabel("bond length $b$")
    ax.legend(fontsize="small")
axes[0].set_ylabel("probability density")
plt.tight_layout()
plt.show()
