#!/usr/bin/env python
r"""
Force Balance
=============

:class:`~pylimer_tools_cpp.MEHPSimulator` paired with :class:`~pylimer_tools_cpp.LinearSystemMEHPSolver`
provides a high-performance implementation of the Maximum Entropy Homogenization Procedure (MEHP)
(:cite:t:`gusev_numerical_2019`, :cite:t:`bernhard_phantom_2025`).

Unlike dynamic sliding slip-links (:class:`~pylimer_tools_cpp.MEHPSlipLinkSolverConfig`), the fixed-link
linear solver models topological entanglements using localized static entanglement links (instantaneous
tetrafunctional nodes, :attr:`~pylimer_tools_cpp.SlipMode.FIXED`) or Hookean entanglement springs,
eliminating slipping along the polymer chain contour to improve numerical stability and physical fidelity.

This example demonstrates how to:

1. Load an end-linked polymer network structure.
2. Sample topological entanglements based on realistic polymer melt density.
3. Relax internal forces using fast preconditioned conjugate gradients with
   :attr:`~pylimer_tools_cpp.StructureSimplificationMode.INACTIVE_THEN_X2F`.
4. Evaluate the macroscopic elastic shear modulus :math:`G` from strand-level :math:`\Gamma` factors.
5. Compare the entangled network modulus against the bare phantom network baseline.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)

from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.io.bead_spring_parameter_provider import (  # noqa: E402
    ParameterType,
    Parameters,
    get_parameters_for_polymer,
)
from pylimer_tools.io.read_lammps_output_file import read_data_file  # noqa: E402
from pylimer_tools_cpp import (  # noqa: E402
    Axis,
    EntanglementFilteringMode,
    EntanglementMode,
    MEHPLinearSolverConfig,
    MEHPSimulator,
    SlipMode,
    StructureSimplificationMode,
    Universe,
)

# %%
# Polymer Parameters & Conversion Factors
# ----------------------------------------
# We load Gaussian bead-spring parameters for PDMS (polydimethylsiloxane),
# providing the mean-squared bond distance :math:`\langle R_0^2 \rangle`,
# melt entanglement density, and unit conversions.

params = get_parameters_for_polymer("PDMS", parameter_type=ParameterType.GAUSSIAN)
assert isinstance(params, Parameters)

r02_slope = params.get("R02")
r02_slope_magnitude = float(r02_slope.to(params.get("distance_units") ** 2).magnitude)
gamma_conversion_factor = float(
    params.get_gamma_conversion_factor().to("MPa").magnitude
)


# %%
# Network Structure Loading
# -------------------------
# Load a pre-equilibrated test network structure:

_fixtures_dir = find_fixtures_dir()
universe = read_data_file(
    str(_fixtures_dir / "structure/network_100_a_46.structure.out")
)
assert isinstance(universe, Universe)
vol = universe.get_volume()

# %%
# Force Balance Relaxation (Entangled vs. Phantom)
# ------------------------------------------------
# We configure two simulations:
#
# 1. **Entangled Network**: Stochastically sampled static entanglement links
#    matching the melt entanglement density, omitting dangling and soluble
#    strands (``filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE``).
# 2. **Phantom Network**: Zero entanglements (``MEHPSimulator(universe)``),
#    providing the baseline elasticity governed solely by permanent chemical
#    crosslinks.

linear_cfg = MEHPLinearSolverConfig(
    simplification_mode=StructureSimplificationMode.INACTIVE_THEN_X2F
)
assert linear_cfg.slip_mode == SlipMode.FIXED

# 1. Entangled network simulation
n_entanglements = int(params.get_entanglement_density() * vol)
mehp_fb = MEHPSimulator.construct_with_random_entanglements(
    universe,
    nr_of_entanglements_to_sample=n_entanglements,
    upper_sampling_cutoff=params.get_sampling_cutoff(),
    same_strand_cutoff=3.0,
    entanglement_mode=EntanglementMode.MERGED_LINKS,
    seed="42",
    filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
)
mehp_fb.run(linear_cfg)

print(
    f"Entangled final residual norm: {mehp_fb.get_residual_norm():.3e} "
    f"(iterations: {mehp_fb.get_nr_of_iterations()})"
)

# 2. Phantom network baseline simulation (0 entanglements)
mehp_phantom = MEHPSimulator(universe)
mehp_phantom.run(linear_cfg)

# %%
# Elastic Modulus & Directional Decomposition
# -------------------------------------------
# The macroscopic shear modulus :math:`G` is computed by summing the strand-level
# :math:`\Gamma` factors:
#
# .. math::
#
#    G = \frac{k_B T}{V} \sum_{i} \Gamma_i

gamma_factors = mehp_fb.get_gamma_factors(r02_slope_magnitude)
shear_modulus = gamma_conversion_factor * np.sum(gamma_factors) / vol

phantom_gammas = mehp_phantom.get_gamma_factors(r02_slope_magnitude)
phantom_modulus = gamma_conversion_factor * np.sum(phantom_gammas) / vol

# Directional shear moduli to evaluate isotropy
gx = (
    gamma_conversion_factor
    * np.sum(mehp_fb.get_gamma_factors_in_dir(Axis.X, r02_slope_magnitude))
    / vol
)
gy = (
    gamma_conversion_factor
    * np.sum(mehp_fb.get_gamma_factors_in_dir(Axis.Y, r02_slope_magnitude))
    / vol
)
gz = (
    gamma_conversion_factor
    * np.sum(mehp_fb.get_gamma_factors_in_dir(Axis.Z, r02_slope_magnitude))
    / vol
)
g_sum = gx + gy + gz

print(f"Shear Modulus (Entangled): {shear_modulus:.4f} MPa")
print(f"Shear Modulus (Phantom)  : {phantom_modulus:.4f} MPa")
print(
    f"Directional Moduli       : Gx={gx:.4f}, Gy={gy:.4f}, Gz={gz:.4f} MPa "
    f"(sum={g_sum:.4f})"
)
print(f"Active weight fraction   : {mehp_fb.get_active_weight_fraction():.3f}")

# %%
# Visualization of Elastic Contributions & Isotropy
# -------------------------------------------------
# We visualize:
#
# - **First figure**: The distribution of strand :math:`\Gamma` factors for active network strands.
#   Phantom network theory predicts :math:`\Gamma_{\text{phantom}} = 1 - 2/f = 0.5` for
#   4-functional crosslinks; topological entanglements substantially enhance individual strand tension.
# - **Second figure**: Modulus comparison between phantom and entangled states, alongside
#   Cartesian components :math:`G_x, G_y, G_z`, showing mechanical isotropy.

active_gammas = gamma_factors[gamma_factors > 1e-4]

# Figure 1: Distribution of Gamma factors
fig, ax1 = plt.subplots(figsize=(7, 4.5))

ax1.hist(
    active_gammas,
    bins=30,
    color="#4C72B0",
    edgecolor="white",
    alpha=0.8,
    density=True,
    label="Active Strands",
)
ax1.axvline(
    0.5,
    color="#C44E52",
    linestyle="--",
    lw=2,
    label=r"Phantom Baseline ($\Gamma = 1 - 2/f = 0.5$)",
)
ax1.axvline(
    np.mean(active_gammas),
    color="#2CA02C",
    linestyle="-",
    lw=2,
    label=rf"Mean $\langle\Gamma\rangle = {np.mean(active_gammas):.2f}$",
)
ax1.set_xlabel(r"Strand Elastic Factor ($\Gamma_i$)", fontsize=11)
ax1.set_ylabel("Probability Density", fontsize=11)
ax1.set_title("Distribution of Strand Elastic Factors", fontsize=12)
ax1.grid(True, linestyle=":", alpha=0.5)
ax1.legend(loc="upper right", framealpha=0.9)
plt.tight_layout()
plt.show()

# Figure 2: Modulus Comparison & Directional Components
fig, ax2 = plt.subplots(figsize=(7, 4.5))
labels = ["Phantom", "Entangled\n(Total)", r"$G_x$", r"$G_y$", r"$G_z$"]
values = [phantom_modulus, shear_modulus, gx, gy, gz]
colors = ["#797979", "#1F77B4", "#4C72B0", "#55A868", "#DD8452"]

bars = ax2.bar(labels, values, color=colors, edgecolor="black", linewidth=0.8)
ax2.axhline(
    shear_modulus / 3.0,
    color="navy",
    linestyle=":",
    alpha=0.7,
    label=r"Isotropic Avg ($G / 3$)",
)
for bar in bars:
    yval = bar.get_height()
    ax2.text(
        bar.get_x() + bar.get_width() / 2.0,
        yval + 0.002,
        f"{yval:.4f}",
        ha="center",
        va="bottom",
        fontsize=9,
    )

ax2.set_ylabel("Modulus [MPa]", fontsize=11)
ax2.set_title("Shear Modulus & Directional Decomposition", fontsize=12)
ax2.grid(True, axis="y", linestyle=":", alpha=0.5)
ax2.legend(loc="upper left", framealpha=0.9)

plt.tight_layout()
plt.show()
