<a id="miller-macosko-theory"></a>

# Miller–Macosko Theory: Published Equations & Misprints

This page tells which function reproduces which equation of the original publications on the
Miller–Macosko theory (MMT), how to translate the systems they describe into the parameters used here,
and which of the printed equations are wrong.
See [Reproducing Published Miller–Macosko Computations](auto_examples/structure_analysis/plot_miller_macosko_literature.html.md) for worked examples,
and [Stoichiometry & Conversion](nomenclature.html.md#nomenclature-stoichiometry) for the definitions of $r$, $p$ and $b_2$.
In short, $p$ is always the conversion of the crosslinkers’ sites, $p_B = r p$.

Below, `mmt` is [`pylimer_tools.calc.miller_macosko_theory`](pylimer_tools.calc.html.md#module-pylimer_tools.calc.miller_macosko_theory), and
`general` is [`pylimer_tools.calc.miller_macosko_generalizations`](pylimer_tools.calc.html.md#module-pylimer_tools.calc.miller_macosko_generalizations).

## Which Function Computes What

| Quantity                                        | Function                                                                                                                                                        | Equations                                                                                                                                                                                                                                                                                                                                                    |
|-------------------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Gel point                                       | `mmt.predict_gelation_point`, `general.predict_mixture_gelation_point`                                                                                          | 41 in Macosko and Miller [[MM76a](acknowledgements.html.md#id5)]; 27 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]; 2.1 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]                                                                                                 |
| $M_n$, $M_w$ before the gel point               | `general.compute_average_molar_masses`                                                                                                                          | 9, 23, 39, 59 in Macosko and Miller [[MM76a](acknowledgements.html.md#id5)]; 1.26, 1.29 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]                                                                                                                                                                    |
| $P(F_A^{out})$, $P(F_B^{out})$                  | `mmt.compute_miller_macosko_probabilities`, `general.compute_mixture_probabilities`                                                                             | 4–24 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]; 5.2–5.12 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)];<br/>19 in Gusev and Schwarz [[GS22](acknowledgements.html.md#id21)]; 15 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)] |
| Soluble fraction                                | `mmt.compute_weight_fraction_of_soluble_material`, `general.compute_mixture_soluble_fraction`                                                                   | 38–41 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]; 2 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]                                                                                                                                                                                  |
| Conversion from a soluble fraction              | `mmt.predict_p_from_w_sol`                                                                                                                                      | inverse of 2 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]                                                                                                                                                                                                                                                               |
| Composition and molar mass of the sol           | `general.compute_sol_composition`                                                                                                                               | 5.14–5.28 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]                                                                                                                                                                                                                                                                     |
| Dangling and elastic fractions                  | `mmt.compute_weight_fraction_of_dangling_chains`, `mmt.compute_weight_fraction_of_backbone`                                                                     | 6.1–6.6 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]; 22, 23 in Gusev and Schwarz [[GS22](acknowledgements.html.md#id21)]                                                                                                                                                                               |
| Effective crosslinks $P(X_{m,f})$, $\mu$, $\nu$ | `mmt.compute_probability_that_crosslink_is_effective`,<br/>`mmt.predict_number_density_of_junction_points`,<br/>`mmt.predict_number_density_of_network_strands` | 43–51 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]; 19–21 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]                                                                                                                                                                              |
| Modulus and trapping factor                     | `mmt.compute_modulus_decomposition`, `mmt.compute_junction_modulus`,<br/>`mmt.compute_entanglement_modulus`, `mmt.compute_trapping_factor`                      | 52–55 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]; 2, 3, 12, 18–22 in Gusev and Schwarz [[GS22](acknowledgements.html.md#id21)];<br/>1, 4, 11, 12, 14 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]                                                              |
| Modulus after extraction of the sol             | `mmt.compute_extracted_modulus`                                                                                                                                 | 3 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]                                                                                                                                                                                                                                                                          |
| Strands with ends of unequal reactivity         | `general.compute_unequal_reactivity_probabilities`,<br/>`general.predict_gelation_point_with_unequal_reactivity`                                                | 9, 11, 24, 26–31, A4 in Miller and Macosko [[MM78](acknowledgements.html.md#id15)], with $a_f = 1$                                                                                                                                                                                                                                        |

**Not implemented** are $M_z$, condensates, and chain-growth (addition) polymerization
(Macosko and Miller [[MM76a](acknowledgements.html.md#id5)], Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]); $M_w$, crosslinkers with unequal sites, and further
$A_2$ for unequal reactivity (Miller and Macosko [[MM78](acknowledgements.html.md#id15)]);
the effective functionality of prepolymers, the number of branches, the longest chain, and
$M_{c,w}$ (Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]).

## Translating Other Systems

**Homopolymerization of** $A_f$, in which $A$ sites react with each other:
every $A$–$A$ bond is a massless, completely reacted $B_2$. Thus, pass `r=1 / p, p=p`, or, for
mixtures, a species of functionality 2 with an amount of $p / 2$ per $A$ site.

**Random crosslinking of long chains** (vulcanization), with the number-average number of repeat units per chain
$x_{n,0}$ (most probable distribution), a fraction $\rho$ of which is crosslinked in pairs:
with $y = \rho (x_{n,0} - 1)$, pass `r=y / (1 + y), p=1, f=4`. The crosslinked pairs of units are the
crosslinkers, with the weight fraction $\rho$, and the other units take the place of the bifunctional strands.

**Crosslinker mass**: [`compute_strand_number_density()`](pylimer_tools.calc.html.md#pylimer_tools.calc.stoichiometric_relationships.compute_strand_number_density) neglects
the crosslinkers. For short strands, as in Gusev and Schwarz [[GS22](acknowledgements.html.md#id21)], pass the mass
per strand *including* the share of the crosslinkers, $M_{B_2} + 2 r M_{A_f} / f$, as the molecular weight.

**Monofunctional strands and entanglements**: entanglements with monofunctional strands are never trapped, so
$T_e = [w_{B_2} (1 - P(F_B^{out}))^2]^2$, with the weight fraction $w_{B_2}$ of the bifunctional strands among
all strands. The functions for the modulus infer it from the network, or, without a network, from $b_2$
*assuming equal molar masses* of the strands. If these differ, pass `w_bifunctional`, e.g. from
[`compute_weight_fractions()`](pylimer_tools.calc.html.md#pylimer_tools.calc.stoichiometric_relationships.compute_weight_fractions). It always has to be passed to
`mmt.compute_trapping_factor`.

## Misprints in the Publications

The functions implement the corrected equations. $P$ is $P(F_A^{out})$.

| Equation                                                                                                                                                                         | Printed                                           | Correct                                                                           |
|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------------------------------------------|-----------------------------------------------------------------------------------|
| Eq. 24 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)], Eq. 5.12 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)] | $\dots - \frac{1}{2}$                             | $\dots - \frac{1}{2} - \frac{a_3}{2 a_4}$, the root of Eq. 22                     |
| Eq. 40 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]                                                                                          | $w_s = P^2 \{1 - \rho [P^2 - 1]\}$                | $w_s = P^2 \{1 + \rho [P^2 - 1]\}$, i.e., $(1 - \rho) P^2 + \rho P^4$             |
| Eq. 56 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]                                                                                          | $\frac{1}{2} P [1 - P]^3$                         | $2 P [1 - P]^3$, from Eqs. 44 and 51                                              |
| Eq. 5.23 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]                                                                                          | $r_{sol} = p_{A,sol} / p_{B,sol}$                 | $r_{sol} = p_{B,sol} / p_{A,sol}$, from Eq. 1.27                                  |
| Eq. 6.3 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]                                                                                           | $\binom{f}{i} P^i [1 - P]^{f-1}$                  | $\binom{f}{i} P^i [1 - P]^{f-i}$, otherwise the probabilities do not add up to 1  |
| Eq. 6.5 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]                                                                                           | $6 P^2 [1 - P] + \frac{M_A}{M_{A_f}} P [1 - P]^2$ | $3 P^2 [1 - P] + 3 \frac{M_A}{M_{A_f}} P [1 - P]^2$, from Eqs. 6.2 to 6.4         |
| Fig. 6 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]                                                                                            | $w_e \approx 0.87$ at $p = 0.9$                   | $w_e = 0.723$. The curves match $P(F_B^{out}) = P^2$, i.e., Eq. 5.9 without $p_B$ |
| Eq. 14 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]                                                                                         | $T_e = \left[\frac{1}{r p} (1 - P)\right]^4$      | $T_e = \left[\frac{1}{p} (1 - P)\right]^4$, from $P = p P(F_B^{out}) + 1 - p$     |
