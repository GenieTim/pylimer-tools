#!/usr/bin/env python
r"""
Reproducing Published Miller--Macosko Computations
==================================================

This example reproduces computations of the original publications on the Miller--Macosko
theory (MMT) with :mod:`~pylimer_tools.calc.miller_macosko_theory` and
:mod:`~pylimer_tools.calc.miller_macosko_generalizations`:

1. the silicone rubber of :cite:t:`miller_calculation_1979`, before and beyond the gel point,
2. homopolymerization and vulcanization (:cite:t:`miller_new_1976a`),
3. strands with ends of unequal reactivity (:cite:t:`miller_average_1978`),
4. the modulus of ideal end-linked networks (:cite:t:`gusev_molecular_2022`), and
5. the modulus of extracted PDMS networks from their soluble fraction (:cite:t:`tsimouri_comparison_2024`).

See :ref:`miller_macosko_theory` for the list of all equations, including the misprinted ones.

Throughout, ``p`` is the conversion of the *crosslinkers'* reactive sites, and :math:`r` is the
number of the crosslinkers' sites divided by the number of the strands' sites.
"""

import matplotlib.pyplot as plt
import numpy as np
from pint import UnitRegistry

from pylimer_tools.calc import miller_macosko_generalizations as general
from pylimer_tools.calc import miller_macosko_theory as mmt
from pylimer_tools.calc.miller_macosko_generalizations import ReactiveSpecies
from pylimer_tools.calc.stoichiometric_relationships import (
    compute_strand_number_density,
)

# %%
# 1. Silicone Rubber Before and Beyond the Gel Point
# --------------------------------------------------
#
# :cite:t:`miller_calculation_1979` consider trifunctional crosslinkers of 329 g/mol and
# bifunctional strands of 11600 g/mol at :math:`r = 1`.
# Before the gel point, the molar mass averages follow from Eq. 39 and 59 in :cite:t:`macosko_new_1976`.
# Beyond it, the sol is again a mixture that has not gelled, but with
# another stoichiometry and conversion (Fig. 4 in :cite:t:`miller_calculation_1979`).

crosslinkers = [ReactiveSpecies(functionality=3, amount=2, molar_mass=329.0)]
strands = [ReactiveSpecies(functionality=2, amount=3, molar_mass=11600.0)]
p_gel = general.predict_mixture_gelation_point(crosslinkers, strands)
print(f"Gel point: p = {p_gel:.4f}")

p_pre = np.linspace(0.0, 0.97 * p_gel, 100)
p_post = np.linspace(1.03 * p_gel, 0.999, 100)
m_w_pre = [
    general.compute_average_molar_masses(crosslinkers, strands, p).weight_average
    for p in p_pre
]
sols = [general.compute_sol_composition(crosslinkers, strands, p) for p in p_post]
m_w_sol = [general.compute_average_molar_masses(*sol).weight_average for sol in sols]

# %%
# The gel consists of pendant and elastically effective material. Note that Fig. 6 in
# :cite:t:`miller_calculation_1979` shows other curves, which do not follow from the
# equations: at :math:`p = 0.9`, it shows :math:`w_e \approx 0.87` instead of 0.72.

mass_crosslinkers = crosslinkers[0].amount * crosslinkers[0].molar_mass
mass_strands = strands[0].amount * strands[0].molar_mass
system = {
    "crosslinker_type": 2,
    "functionality_per_type": {1: 2, 2: 3},
    "weight_fractions": {
        1: mass_strands / (mass_crosslinkers + mass_strands),
        2: mass_crosslinkers / (mass_crosslinkers + mass_strands),
    },
    "r": 1.0,
}
p_gelled = np.linspace(p_gel, 1.0, 200)
w_sol = [
    mmt.compute_weight_fraction_of_soluble_material(p=p, **system) for p in p_gelled
]
w_pendant = [
    mmt.compute_weight_fraction_of_dangling_chains(p=p, **system) for p in p_gelled
]
w_elastic = [mmt.compute_weight_fraction_of_backbone(p=p, **system) for p in p_gelled]

fig, (ax_mass, ax_fractions) = plt.subplots(1, 2, figsize=(11, 4.2))
ax_mass.semilogy(p_pre, m_w_pre, label=r"$M_w$")
ax_mass.semilogy(p_post, m_w_sol, "--", label=r"$M_{w,sol}$")
ax_mass.axvline(p_gel, color="gray", linestyle=":", label="Gel point")
ax_mass.set(xlabel="Conversion $p$", ylabel="Molar mass [g/mol]")
ax_mass.legend()
ax_fractions.plot(p_gelled, w_sol, label="Soluble, $w_s$")
ax_fractions.plot(p_gelled, w_pendant, "--", label="Pendant, $w_p$")
ax_fractions.plot(p_gelled, w_elastic, "-.", label="Effective, $w_e$")
ax_fractions.set(xlabel="Conversion $p$", ylabel="Weight fraction")
ax_fractions.legend()
fig.suptitle(r"$A_3 + B_2$ silicone rubber (Miller et al., 1979)")
fig.tight_layout()
plt.show()

# %%
# Polydisperse strands only require their weight-average molar mass in addition. For
# :math:`f = 4`, :math:`M_w = 2.2 M_n` and :math:`p = 0.559`, 380000 g/mol are
# printed on p. 275 in :cite:t:`miller_calculation_1979`.

m_w_polydisperse = general.compute_average_molar_masses(
    [ReactiveSpecies(4, 1, 329.0)],
    [ReactiveSpecies(2, 2, 11600.0, weight_average_molar_mass=2.2 * 11600.0)],
    p=0.559,
).weight_average
print(f"M_w with polydisperse strands: {m_w_polydisperse:.0f} g/mol")

# %%
# 2. Homopolymerization and Vulcanization
# ---------------------------------------
#
# If the sites of :math:`A_f` react with each other, every bond can be regarded as a massless,
# completely reacted :math:`B_2`, i.e., :math:`r = 1 / p` (Fig. 1 in :cite:t:`miller_new_1976a`).
#
# If a fraction :math:`\rho` of the repeat units of long chains with :math:`x_{n,0}` units
# is crosslinked, use :math:`f = 4`, :math:`p = 1` and :math:`r = y / (1 + y)`,
# where :math:`y = \rho (x_{n,0} - 1)` (Fig. 4 in :cite:t:`miller_new_1976a`).

fig, (ax_homo, ax_vulcanized) = plt.subplots(1, 2, figsize=(11, 4.2))

p_homo = np.linspace(0.01, 1.0, 200)
alpha_homo = np.array(
    [mmt.compute_miller_macosko_probabilities(r=1 / p, p=p, f=4)[0] for p in p_homo]
)
ax_homo.set(xlabel="Conversion $p$", title="Homopolymerization of $A_4$")

x_n0 = 1000
crosslinks_per_chain = np.linspace(0.01, 5, 200)
y_values = crosslinks_per_chain / x_n0 * (x_n0 - 1)
alpha_vulcanized = np.array(
    [
        mmt.compute_miller_macosko_probabilities(r=y / (1 + y), p=1.0, f=4)[0]
        for y in y_values
    ]
)
ax_vulcanized.set(
    xlabel=r"Crosslinked units per chain, $\rho x_{n,0}$",
    title="Vulcanization of long chains",
)

for ax, x, alphas, sol_exponent in (
    (ax_homo, p_homo, alpha_homo, 4),
    # neglecting the few crosslinked units (Eq. 41), the mass is in units with two arms
    (ax_vulcanized, crosslinks_per_chain, alpha_vulcanized, 2),
):
    ax.plot(x, alphas**sol_exponent, label="$w_s$")
    for m, style in ((3, "--"), (4, "-.")):
        ax.plot(
            x,
            [
                mmt.compute_probability_that_crosslink_is_effective(4, m, a)
                for a in alphas
            ],
            style,
            label=f"$P(X_{{{m},4}})$",
        )
    ax.set_ylabel("Weight fraction or probability")
    ax.legend()
fig.tight_layout()
plt.show()

# %%
# 3. Ends of Unequal Reactivity
# -----------------------------
#
# If one end of each strand reacts :math:`\rho = k_1 / k_2` times faster than the other one,
# gelation is delayed (Fig. 4 and 7 in :cite:t:`miller_average_1978`). For :math:`A_3` and
# :math:`r = 1`, the gel point shifts from 0.707 to at most 0.75.

fig, ax = plt.subplots(figsize=(6, 4.2))
mass_a, mass_b = 1000.0 / 3, 174.0 / 2  # per site, at r = 1
for ratio, style in ((1.0, "-"), (7.0, "--"), (50.0, "-.")):
    p_gel_ratio = general.predict_gelation_point_with_unequal_reactivity(1.0, 3, ratio)
    print(f"Gel point for k1/k2 = {ratio:g}: p = {p_gel_ratio:.4f}")
    p_values = np.linspace(0.6, 1.0, 200)
    states = [
        general.compute_unequal_reactivity_probabilities(1.0, p, 3, ratio)
        for p in p_values
    ]
    ax.plot(
        p_values,
        [
            (
                mass_a * state.p_f_a_out**3
                + mass_b * state.p_f_b_out_fast * state.p_f_b_out_slow
            )
            / (mass_a + mass_b)
            for state in states
        ],
        style,
        label=f"$k_1/k_2 = {ratio:g}$",
    )
ax.set(xlabel="Conversion $p$", ylabel="Soluble fraction $w_s$")
ax.legend()
fig.tight_layout()
plt.show()

# %%
# 4. Modulus of Ideal End-Linked Networks
# ---------------------------------------
#
# :cite:t:`gusev_molecular_2022` split the modulus into the contributions of the junctions
# and of the trapped entanglements (Eq. 21), for :math:`r = 1`. Here, both are shown
# as dimensionless factors, relative to :math:`\nu k_B T` and :math:`G_e(1)`.

print("\n f     p   G'/(nu kT)   T_e")
for f, p in ((3, 0.85), (3, 0.95), (4, 0.90), (4, 0.98)):
    network = {
        "functionality_per_type": {1: 2, 2: f},
        "r": 1.0,
        "p": p,
        "crosslinker_number_density": 2 / f,  # per strand, for r = 1
    }
    phantom_factor = mmt.predict_number_density_of_network_strands(
        **network
    ) - mmt.predict_number_density_of_junction_points(**network)
    beta = mmt.compute_miller_macosko_probabilities(r=1.0, p=p, f=f).p_f_b_out
    print(
        f" {f}  {p:.2f}       {phantom_factor:.4f}   {mmt.compute_trapping_factor(beta):.4f}"
    )

# %%
# 5. Modulus of Extracted PDMS Networks
# -------------------------------------
#
# :cite:t:`tsimouri_comparison_2024` determine the conversion from the measured soluble
# fraction (Eq. 2), and use it to predict the modulus after the extraction of the sol (Eq. 3).
# The following are three networks from their Table 1, with strands of 7569 g/mol and
# :math:`f = 4`, and with :math:`G_e(1) = 0.207` MPa as in their Fig. 3.
#
# The conversion :math:`p` is less than the maximum of :math:`1/r`. If the measured soluble fraction
# is less than possible, :func:`~pylimer_tools.calc.miller_macosko_theory.predict_p_from_w_sol`
# raises a ``ValueError``; the authors use the maximum conversion in this case.

ureg = UnitRegistry()
strand_density = compute_strand_number_density(
    mw_bifunctional=7569 * ureg("g/mol"), density=0.97 * ureg("g/cm^3")
)
print("\n     r    W_sol        p   G [MPa]")
for r, soluble_fraction in ((1.420, 0.1076), (1.226, 0.0431), (1.090, 0.0189)):
    conversion = mmt.predict_p_from_w_sol(
        soluble_fraction,
        crosslinker_type=2,
        functionality_per_type={1: 2, 2: 4},
        weight_fractions={1: 1.0, 2: 0.0},  # the mass of the crosslinkers is neglected
        r=r,
    )
    modulus = mmt.compute_extracted_modulus(
        p=conversion,
        r=r,
        f=4,
        g_e_1=0.207 * ureg.MPa,
        w_sol=soluble_fraction,
        xlink_concentration_0=2 * r / 4 * strand_density,
        ureg=ureg,
        temperature=298 * ureg.kelvin,
    )
    print(f" {r:.3f}   {soluble_fraction:.4f}   {conversion:.4f}    {modulus.m:.4f}")
