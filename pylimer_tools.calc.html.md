# pylimer_tools.calc package

## Submodules

## pylimer_tools.calc.miller_macosko_generalizations module

Generalizations of the Miller-Macosko theory beyond $A_f + B_2 + B_1$ with equal reactivity:

- mixtures of species with any functionality, $\sum_i A_{f_i} + \sum_j B_{g_j}$,
  see Macosko and Miller [[MM76a](acknowledgements.html.md#id5)] and Miller and Macosko [[MM76b](acknowledgements.html.md#id6)],
- average molar masses before the gel point, see Macosko and Miller [[MM76a](acknowledgements.html.md#id5)],
- the composition of the sol beyond the gel point, see Miller *et al.* [[MVM79](acknowledgements.html.md#id16)], and
- strands with two ends of unequal reactivity, see Miller and Macosko [[MM78](acknowledgements.html.md#id15)].

As in [`miller_macosko_theory`](#module-pylimer_tools.calc.miller_macosko_theory), `p` is the conversion $p_A$ of the
$A$ sites, $A$ sites react with $B$ sites only, and there are no loops in finite molecules.

#### NOTE
The homopolymerization of $A_f$, in which $A$ sites react with each other, is
included: every bond is a massless, completely reacted $B_2$, of which there are
$p / 2$ per $A$ site. See [Miller–Macosko Theory: Published Equations & Misprints](miller_macosko_theory.html.md#miller-macosko-theory).

### *class* pylimer_tools.calc.miller_macosko_generalizations.AverageMolarMasses(number_average: [float](https://docs.python.org/3/builtins/functions.html#float) | [pint.Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), weight_average: [float](https://docs.python.org/3/builtins/functions.html#float) | [pint.Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity))

Bases: [`NamedTuple`](https://docs.python.org/3/library/typing.html#typing.NamedTuple)

Averages of the molar mass, in the units of the molar masses of the species.

Create new instance of AverageMolarMasses(number_average, weight_average)

#### number_average *: [float](https://docs.python.org/3/builtins/functions.html#float) | [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)*

The number average $M_n$

#### weight_average *: [float](https://docs.python.org/3/builtins/functions.html#float) | [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)*

The weight average $M_w$

### *class* pylimer_tools.calc.miller_macosko_generalizations.MixtureComposition(a_species: [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], b_species: [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], p: [float](https://docs.python.org/3/builtins/functions.html#float))

Bases: [`NamedTuple`](https://docs.python.org/3/library/typing.html#typing.NamedTuple)

A mixture of reactive species, and how far it has reacted.

Create new instance of MixtureComposition(a_species, b_species, p)

#### a_species *: [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)]*

The species with $A$ sites

#### b_species *: [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)]*

The species with $B$ sites

#### p *: [float](https://docs.python.org/3/builtins/functions.html#float)*

The conversion of the $A$ sites

### *class* pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies(functionality: [int](https://docs.python.org/3/builtins/functions.html#int), amount: [float](https://docs.python.org/3/builtins/functions.html#float), molar_mass: [float](https://docs.python.org/3/builtins/functions.html#float) | [pint.Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) = 0.0, weight_average_molar_mass: [float](https://docs.python.org/3/builtins/functions.html#float) | [pint.Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None)

Bases: [`NamedTuple`](https://docs.python.org/3/library/typing.html#typing.NamedTuple)

A species of molecules with equal numbers of reactive sites.

Create new instance of ReactiveSpecies(functionality, amount, molar_mass, weight_average_molar_mass)

#### amount *: [float](https://docs.python.org/3/builtins/functions.html#float)*

The amount of molecules, before the reaction, in any unit common to all species

#### functionality *: [int](https://docs.python.org/3/builtins/functions.html#int)*

The number of reactive sites per molecule, at least 1

#### molar_mass *: [float](https://docs.python.org/3/builtins/functions.html#float) | [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)*

The number-average molar mass $M_n$, in any unit common to all species

#### weight_average_molar_mass *: [float](https://docs.python.org/3/builtins/functions.html#float) | [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None)*

The weight-average molar mass $M_w$. None if monodisperse

### *class* pylimer_tools.calc.miller_macosko_generalizations.UnequalReactivityProbabilities(q_fast: [float](https://docs.python.org/3/builtins/functions.html#float), q_slow: [float](https://docs.python.org/3/builtins/functions.html#float), p_f_a_out: [float](https://docs.python.org/3/builtins/functions.html#float), p_f_b_out_fast: [float](https://docs.python.org/3/builtins/functions.html#float), p_f_b_out_slow: [float](https://docs.python.org/3/builtins/functions.html#float))

Bases: [`NamedTuple`](https://docs.python.org/3/library/typing.html#typing.NamedTuple)

The state of a network whose strands have a fast and a slow reacting end.

Create new instance of UnequalReactivityProbabilities(q_fast, q_slow, p_f_a_out, p_f_b_out_fast, p_f_b_out_slow)

#### p_f_a_out *: [float](https://docs.python.org/3/builtins/functions.html#float)*

$\alpha = P(F_A^{out})$, looking out from a site of a crosslinker

#### p_f_b_out_fast *: [float](https://docs.python.org/3/builtins/functions.html#float)*

$\beta_1 = P(F_{B^1}^{out})$, looking out from a fast end

#### p_f_b_out_slow *: [float](https://docs.python.org/3/builtins/functions.html#float)*

$\beta_2 = P(F_{B^2}^{out})$, looking out from a slow end

#### q_fast *: [float](https://docs.python.org/3/builtins/functions.html#float)*

The conversion $q_1$ of the fast ends

#### q_slow *: [float](https://docs.python.org/3/builtins/functions.html#float)*

The conversion $q_2$ of the slow ends

### pylimer_tools.calc.miller_macosko_generalizations.compute_average_molar_masses(a_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], b_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], p: [float](https://docs.python.org/3/builtins/functions.html#float)) → [AverageMolarMasses](#pylimer_tools.calc.miller_macosko_generalizations.AverageMolarMasses)

Compute the number- and the weight-average molar mass before the gel point,

$$
M_n &= \frac{m}{\sum_i A_{f_i} + \sum_j B_{g_j} - p_A N_A}

M_w &= \frac{1}{m} \left[\sum_i A_{f_i} M_{A_{f_i}}^2 + \sum_j B_{g_j} M_{B_{g_j}}^2
+ p_A N_A \frac{p_A (f_e - 1) M_b^2 + p_B (g_e - 1) M_a^2 + 2 M_a M_b}
{1 - p_A p_B (f_e - 1) (g_e - 1)}\right]
$$

with the total mass $m$, the number of $A$ sites $N_A$, and the averages over the sites
of the functionalities ($f_e$, $g_e$) and molar masses ($M_a$, $M_b$).
For polydisperse species, $M^2$ is the product of their number- and weight-average molar masses.

Source:
: - Eqs. 39 and 59 in Macosko and Miller [[MM76a](acknowledgements.html.md#id5)]
  - Eqs. 1.26 and 1.29 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]

* **Parameters:**
  * **a_species** – The species with $A$ sites
  * **b_species** – The species with $B$ sites
  * **p** – The conversion of the $A$ sites, $p_A \in [0, \min(1, 1/r)]$
* **Returns:**
  The average molar masses, in the units of the molar masses of the species
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If the mixture has gelled. For the averages of its sol, pass the result of
  [`compute_sol_composition()`](#pylimer_tools.calc.miller_macosko_generalizations.compute_sol_composition)

### pylimer_tools.calc.miller_macosko_generalizations.compute_mixture_probabilities(a_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], b_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], p: [float](https://docs.python.org/3/builtins/functions.html#float)) → [MillerMacoskoProbabilities](#pylimer_tools.calc.miller_macosko_theory.MillerMacoskoProbabilities)

Compute the probabilities $\alpha = P(F_A^{out})$ and $\beta = P(F_B^{out})$
that looking out from a random $A$ or $B$ site leads to a finite chain,

$$
\alpha &= 1 - p_A + p_A \sum_j b_{g_j} \beta^{g_j - 1}

\beta &= 1 - p_B + p_B \sum_i a_{f_i} \alpha^{f_i - 1}
$$

with the fractions $a_{f_i}$, $b_{g_j}$ of the sites that belong to each species.
A molecule with $f$ sites of type $A$ is in the sol with probability $\alpha^f$, and
is an effective crosslink of degree $m$ with the probability given by
[`compute_probability_that_crosslink_is_effective()`](#pylimer_tools.calc.miller_macosko_theory.compute_probability_that_crosslink_is_effective).

Source:
: - Eqs. 17 to 21 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]. In Eq. 24, the closed form for
    $A_4 + A_3 + A_2 + A_1 + B_2$, the term $- a_3 / (2 a_4)$ is missing.

* **Parameters:**
  * **a_species** – The species with $A$ sites
  * **b_species** – The species with $B$ sites
  * **p** – The conversion of the $A$ sites, $p_A \in [0, \min(1, 1/r)]$
* **Returns:**
  The probabilities $\alpha$ and $\beta$

### pylimer_tools.calc.miller_macosko_generalizations.compute_mixture_soluble_fraction(a_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], b_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], p: [float](https://docs.python.org/3/builtins/functions.html#float)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the weight fraction of soluble material
$W_{sol} = \sum_i w_{A_{f_i}} \alpha^{f_i} + \sum_j w_{B_{g_j}} \beta^{g_j}$.

Source:
: - Eq. 39 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]

* **Parameters:**
  * **a_species** – The species with $A$ sites
  * **b_species** – The species with $B$ sites
  * **p** – The conversion of the $A$ sites, $p_A \in [0, \min(1, 1/r)]$
* **Returns:**
  The weight fraction of soluble material

### pylimer_tools.calc.miller_macosko_generalizations.compute_mixture_stoichiometric_imbalance(a_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], b_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)]) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the stoichiometric imbalance $r = \sum_i f_i A_{f_i} / \sum_j g_j B_{g_j}$.

Source:
: - Eq. 30 in Macosko and Miller [[MM76a](acknowledgements.html.md#id5)]

* **Parameters:**
  * **a_species** – The species with $A$ sites
  * **b_species** – The species with $B$ sites
* **Returns:**
  The stoichiometric imbalance r

### pylimer_tools.calc.miller_macosko_generalizations.compute_sol_composition(a_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], b_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], p: [float](https://docs.python.org/3/builtins/functions.html#float)) → [MixtureComposition](#pylimer_tools.calc.miller_macosko_generalizations.MixtureComposition)

Compute what the sol consists of, and how far it has reacted.

The sol is again an ideal, but not gelled mixture. Thus, the result can be used with
the functions for the pre-gel regime, e.g., with
[`compute_average_molar_masses()`](#pylimer_tools.calc.miller_macosko_generalizations.compute_average_molar_masses).

Source:
: - Eqs. 5.19 to 5.23 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]. Eq. 5.23 is a misprint of
    $r_{sol} = p_{B,sol} / p_{A,sol}$.

* **Parameters:**
  * **a_species** – The species with $A$ sites
  * **b_species** – The species with $B$ sites
  * **p** – The conversion of the $A$ sites, $p_A \in [0, \min(1, 1/r)]$
* **Returns:**
  The species in the sol, in the units of the given amounts, and the conversion of their $A$ sites
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If there is no sol

### pylimer_tools.calc.miller_macosko_generalizations.compute_unequal_reactivity_probabilities(r: [float](https://docs.python.org/3/builtins/functions.html#float), p: [float](https://docs.python.org/3/builtins/functions.html#float), f: [int](https://docs.python.org/3/builtins/functions.html#int), reactivity_ratio: [float](https://docs.python.org/3/builtins/functions.html#float)) → [UnequalReactivityProbabilities](#pylimer_tools.calc.miller_macosko_generalizations.UnequalReactivityProbabilities)

Compute the conversions and Macosko and Miller’s probabilities for $A_f + B_2$,
where one end of every strand reacts faster than the other one by the factor
$\rho = k_1 / k_2$, e.g., since they are primary and secondary groups.

The conversions follow from $1 - q_1 = (1 - q_2)^{\rho}$ and $q_1 + q_2 = 2 r p_A$.
Then, $\alpha$ is the one of equal reactivity with $r p_A^2$ replaced by $q_1 q_2 / r$, and
$\beta_i = 1 - q_i (1 - \alpha^{f-1})$.

The probability of a strand to be soluble is $\beta_1 \beta_2$, to be dangling
$\beta_1 (1 - \beta_2) + \beta_2 (1 - \beta_1)$, and to be effective
$(1 - \beta_1) (1 - \beta_2)$, the square of which is the trapping factor.
For crosslinkers, use $\alpha$ as for equal reactivity.

Source:
: - Eqs. 9, 11, 26 to 31 and A4 in Miller and Macosko [[MM78](acknowledgements.html.md#id15)] (“System 1”, with $a_f = 1$)

* **Parameters:**
  * **r** – The stoichiometric imbalance
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$
  * **f** – The functionality of the crosslinkers
  * **reactivity_ratio** – The ratio $\rho \geq 1$ of the rate constants of the fast and the slow ends
* **Returns:**
  The conversions of the two ends, and the probabilities to look out onto finite chains

### pylimer_tools.calc.miller_macosko_generalizations.predict_gelation_point_with_unequal_reactivity(r: [float](https://docs.python.org/3/builtins/functions.html#float), f: [int](https://docs.python.org/3/builtins/functions.html#int), reactivity_ratio: [float](https://docs.python.org/3/builtins/functions.html#float)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the critical crosslinker conversion for gelation of $A_f + B_2$, where the ends of the
strands are of unequal reactivity, i.e., the conversion at which $q_1 q_2 (f - 1) = r$.

Source:
: - Eq. 24 in Miller and Macosko [[MM78](acknowledgements.html.md#id15)] (with $a_f = 1$)

* **Parameters:**
  * **r** – The stoichiometric imbalance
  * **f** – The functionality of the crosslinkers
  * **reactivity_ratio** – The ratio $\rho \geq 1$ of the rate constants of the fast and the slow ends
* **Returns:**
  The conversion $p_A$ at gelation, or `math.inf` if gelation is impossible

### pylimer_tools.calc.miller_macosko_generalizations.predict_mixture_gelation_point(a_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)], b_species: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[ReactiveSpecies](#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)]) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the critical conversion of the $A$ sites for gelation,
$p_{gel} = [r (f_e - 1) (g_e - 1)]^{-1/2}$, with the site-average functionalities
$f_e = \sum_i a_{f_i} f_i$ and $g_e = \sum_j b_{g_j} g_j$.

Source:
: - Eq. 41 in Macosko and Miller [[MM76a](acknowledgements.html.md#id5)]

* **Parameters:**
  * **a_species** – The species with $A$ sites
  * **b_species** – The species with $B$ sites
* **Returns:**
  The conversion at gelation, or `math.inf` if it is more than the maximum of $\min(1, 1/r)$

## pylimer_tools.calc.miller_macosko_theory module

This module provides access to various computations introduced in the Miller-Macosko theory.
See Miller and Macosko [[MM76b](acknowledgements.html.md#id6)] and Macosko and Miller [[MM76a](acknowledgements.html.md#id5)].

Additional references used in the development of this module include
Langley [[Lan68](acknowledgements.html.md#id22)], Miller and Macosko [[MM78](acknowledgements.html.md#id15)],
Valles and Macosko [[VM79](acknowledgements.html.md#id17)], Miller *et al.* [[MVM79](acknowledgements.html.md#id16)],
Venkataraman *et al.* [[VCC+89](acknowledgements.html.md#id19)], Patel *et al.* [[PMC+92](acknowledgements.html.md#id14)],
Aoyama *et al.* [[AYU21](acknowledgements.html.md#id13)], Gusev and Schwarz [[GS22](acknowledgements.html.md#id21)],
and Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)].

#### CAUTION
Not all systems are supported yet.
In particular, for most methods, only A_f and B_2 is supported.
Also, the systems are mostly assumed to be end-linked and monodisperse,
and all reactive sites of a kind to be equally reactive.
See [`miller_macosko_generalizations`](#module-pylimer_tools.calc.miller_macosko_generalizations) for mixtures of any functionalities,
average molar masses before the gel point, the composition of the sol, and
the unequal reactivity of Miller and Macosko [[MM78](acknowledgements.html.md#id15)],
and [Miller–Macosko Theory: Published Equations & Misprints](miller_macosko_theory.html.md#miller-macosko-theory) for the equations of the original publications,
including their misprints.

#### NOTE
Throughout this module, the conversion `p` is the *crosslinker conversion*
$p_A \in [0, \min(1, 1/r)]$, i.e., the fraction of the crosslinkers’ reactive
sites that have reacted, as computed by
[`compute_crosslinker_conversion()`](#pylimer_tools.calc.structure_analysis.compute_crosslinker_conversion).
It is *not* the conversion of the minority species, $p_{\min} = \max(1, r) \, p_A$,
as computed by [`compute_extent_of_reaction()`](#pylimer_tools.calc.structure_analysis.compute_extent_of_reaction).
The two only agree for $r \leq 1$.
See [Stoichiometry & Conversion](nomenclature.html.md#nomenclature-stoichiometry) for the definitions of
$r$, $p_A$, $p_{\min}$, $f$ and $b_2$.

### *class* pylimer_tools.calc.miller_macosko_theory.MillerMacoskoProbabilities(p_f_a_out: [float](https://docs.python.org/3/builtins/functions.html#float), p_f_b_out: [float](https://docs.python.org/3/builtins/functions.html#float))

Bases: [`NamedTuple`](https://docs.python.org/3/library/typing.html#typing.NamedTuple)

Probabilities that looking out from a reactive site leads to a finite chain.

Create new instance of MillerMacoskoProbabilities(p_f_a_out, p_f_b_out)

#### p_f_a_out *: [float](https://docs.python.org/3/builtins/functions.html#float)*

$\alpha = P(F_A^{out})$, looking out from a site of a crosslinker

#### p_f_b_out *: [float](https://docs.python.org/3/builtins/functions.html#float)*

$\beta = P(F_B^{out})$, looking out from a site of a strand

### *class* pylimer_tools.calc.miller_macosko_theory.ModulusDecomposition(g_mmt_phantom: [pint.Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), g_mmt_entanglement: [pint.Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), g_anm: [pint.Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), g_pnm: [pint.Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity))

Bases: [`NamedTuple`](https://docs.python.org/3/library/typing.html#typing.NamedTuple)

Estimates of the plateau modulus, all in MPa.

Create new instance of ModulusDecomposition(g_mmt_phantom, g_mmt_entanglement, g_anm, g_pnm)

#### g_anm *: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)*

The ideal affine network model (ANM) estimate, $\nu_{B_2} k_B T$

#### g_mmt_entanglement *: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)*

The entanglement contribution to the MMT modulus

#### g_mmt_phantom *: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)*

The phantom contribution to the MMT modulus

#### g_pnm *: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)*

The ideal phantom network model (PNM) estimate, $(1 - 2/f) \nu_{B_2} k_B T$

### pylimer_tools.calc.miller_macosko_theory.compute_entanglement_modulus(g_e_1: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, p: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, r: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, f: [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, beta: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, w_bifunctional: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Compute MMT’s entanglement contribution to the equilibrium shear modulus, given by
$k_B T \epsilon_e T_e$.

Source:
: - Eq. 52 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]
  - Eq. 21 in Gusev and Schwarz [[GS22](acknowledgements.html.md#id21)]

* **Parameters:**
  * **g_e_1** – The melt entanglement modulus $G_e(1) = k_B T \epsilon_e$
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The type of the junctions/crosslinkers to select them in the network
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$
  * **r** – The stoichiometric imbalance
  * **f** – The functionality of the crosslinkers
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2. Defaults to 1.0 if `network` is not specified,
    otherwise inferred from `network`.
  * **beta** – $P(F_b^{out})$, optional
  * **w_bifunctional** – The weight fraction of the bifunctional strands among all strands, see
    [`compute_trapping_factor()`](#pylimer_tools.calc.miller_macosko_theory.compute_trapping_factor). By default inferred from
    `network`, or, if that is not specified, from `b2` for strands of equal molar mass.
* **Returns:**
  $T_e \cdot G_e(1)$, in MPa

### pylimer_tools.calc.miller_macosko_theory.compute_extracted_modulus(p: [float](https://docs.python.org/3/builtins/functions.html#float), r: [float](https://docs.python.org/3/builtins/functions.html#float), f: [int](https://docs.python.org/3/builtins/functions.html#int), g_e_1: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), w_sol: [float](https://docs.python.org/3/builtins/functions.html#float), xlink_concentration_0: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry), temperature: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) = 1.0, w_bifunctional: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Compute MMT’s modulus, assuming the soluble fraction is removed,

$$
G = (1 - W_{sol})^{-1/3} G_{junctions} + (1 - W_{sol})^{-2} T_e G_e(1)

$$

where all parameters refer to the network before the extraction.

Source:
: - Eq. 3 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]

* **Parameters:**
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$
  * **r** – The stoichiometric imbalance
  * **f** – The functionality of the crosslinkers
  * **g_e_1** – The melt entanglement modulus $G_e(1) = k_B T \epsilon_e$
  * **w_sol** – The soluble fraction (to be removed)
  * **xlink_concentration_0** – [A_f]_0 before the extraction, in 1/volume units
  * **ureg** – The unit registry to use
  * **temperature** – The temperature; defaults to room temperature (25 °C)
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2
  * **w_bifunctional** – The weight fraction of the bifunctional strands among all strands, see
    [`compute_trapping_factor()`](#pylimer_tools.calc.miller_macosko_theory.compute_trapping_factor). By default inferred
    from `b2` for strands of equal molar mass.
* **Returns:**
  The modulus of the extracted network, in MPa
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If a parameter is out of range, or has the wrong dimensionality

### pylimer_tools.calc.miller_macosko_theory.compute_junction_modulus(p: [float](https://docs.python.org/3/builtins/functions.html#float), r: [float](https://docs.python.org/3/builtins/functions.html#float), xlink_concentration_0: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry), f: [int](https://docs.python.org/3/builtins/functions.html#int), temperature: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Compute MMT’s junction modulus, given by
$G_{junctions} = k_B T [A_f]_0 \sum_{m=3}^{f} \frac{m-2}{2} P(X_{m,f})$.

Source:
: - Eqs. 51 and 54 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]
  - Eq. 18 in Gusev and Schwarz [[GS22](acknowledgements.html.md#id21)]
  - Eq. 4 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]

* **Parameters:**
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$
  * **r** – The stoichiometric imbalance
  * **xlink_concentration_0** – [A_f]_0, in 1/volume units
  * **ureg** – The unit registry to use
  * **f** – The functionality of the crosslinkers
  * **temperature** – The temperature; defaults to room temperature (25 °C)
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2. Defaults to 1.0
* **Returns:**
  The junction modulus contribution, in MPa
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If a parameter is out of range, or has the wrong dimensionality

### pylimer_tools.calc.miller_macosko_theory.compute_miller_macosko_probabilities(r: [float](https://docs.python.org/3/builtins/functions.html#float), p: [float](https://docs.python.org/3/builtins/functions.html#float), f: [int](https://docs.python.org/3/builtins/functions.html#int), b2: [float](https://docs.python.org/3/builtins/functions.html#float) = 1.0) → [MillerMacoskoProbabilities](#pylimer_tools.calc.miller_macosko_theory.MillerMacoskoProbabilities)

Compute Macosko and Miller’s probabilities $P(F_A)$ and $P(F_B)$
i.e., the probability that a randomly chosen A (crosslink) or B (strand-end),
respectively, is the start of a finite chain.

With $K = r p^2 b_2$, the recursion of the theory is
$K \alpha^{f-1} - \alpha + 1 - K = 0$. It always has the trivial root
$\alpha = 1$. Dividing by $(\alpha - 1)$ leaves

$$
K \sum_{k=0}^{f-2} \alpha^k = 1

$$

whose left-hand side increases strictly with $\alpha$. Thus, there is exactly
one root in $[0, 1)$ beyond the gel point, i.e. for $K (f - 1) > 1$, and none otherwise:
then, all chains are finite, and both probabilities are 1.

Sources:
: - Eqs. 11 to 16 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]
  - Patel *et al.* [[PMC+92](acknowledgements.html.md#id14)] (with monofunctional chains, f = 4)
  - Urayama *et al.* [[UMTK04](acknowledgements.html.md#id18)] (with monofunctional chains, f = 3)

#### NOTE
Currently, only systems with B_2, B_1 and A_f are supported.
For other functionality distributions, see
[`compute_mixture_probabilities()`](#pylimer_tools.calc.miller_macosko_generalizations.compute_mixture_probabilities).

* **Parameters:**
  * **r** – The stoichiometric imbalance
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$
  * **f** – The functionality of the crosslinker
  * **b2** – The fraction of reactive B sites belonging to bifunctional chains;
    defaults to 1.0 for no monofunctional chains (0.0 for pure $B_1$).
    Can be computed e.g. as $b_2 = \frac{2 \cdot [B_2]}{[B_1] + 2 \cdot [B_2]}$
* **Returns:**
  The probabilities $\alpha = P(F_A)$ and $\beta = P(F_B)$
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If a parameter is out of range

### pylimer_tools.calc.miller_macosko_theory.compute_modulus_decomposition(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, `*`, g_e_1: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, unit_style: [None](https://docs.python.org/3/builtins/constants.html#None) | [UnitStyle](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyle) = None, crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, r: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, p: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, f: [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, nu: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, temperature: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, functionality_per_type: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, w_bifunctional: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [ModulusDecomposition](#pylimer_tools.calc.miller_macosko_theory.ModulusDecomposition)

Compute four different estimates of the plateau modulus, using MMT, ANM and PNM.

The quantities passed can belong to any unit registry.

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **g_e_1** – The melt entanglement modulus $G_e(1)$ of the polymer, e.g., the parameter `"Ge"` of
    [`get_parameters_for_polymer()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.get_parameters_for_polymer)
  * **ureg** – The unit registry the results shall belong to. Defaults to the one of `unit_style`
  * **unit_style** – The unit style of the network. Required if `nu` is to be computed from the network
  * **crosslinker_type** – The type of the junctions/crosslinkers to select them in the network
  * **r** – The stoichiometric imbalance. Optional if network is specified
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$. Optional if network is specified
  * **f** – The functionality of the the crosslinker. Optional if network is specified
  * **nu** – The number density of reactive strands $[B_2]_0 + [B_1]_0$, in 1/volume units.
    Optional if network is specified
  * **temperature** – The temperature to compute the modulus at. Default: 298.15 K
  * **functionality_per_type** – a dictionary with key: type, and value: functionality of this atom type.
    Optional, can be passed to improve performance
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2. Defaults to 1.0 if `network` is not specified,
    otherwise inferred from `network`.
  * **w_bifunctional** – The weight fraction of the bifunctional strands among all strands, see
    [`compute_trapping_factor()`](#pylimer_tools.calc.miller_macosko_theory.compute_trapping_factor). By default inferred from
    `network`, or, if that is not specified, from `b2` for strands of equal molar mass.
* **Returns:**
  The four estimates, in MPa: The phantom
  (see also [`pylimer_tools.calc.miller_macosko_theory.compute_junction_modulus()`](#pylimer_tools.calc.miller_macosko_theory.compute_junction_modulus))
  and the entanglement contribution to the MMT modulus, and the ideal ANM and PNM estimates.
  Only the bifunctional strands,
  $\nu_{B_2} = \frac{b_2}{2 - b_2} \nu$, count for the latter two, since
  monofunctional strands can never bear load.
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If a parameter is missing, out of range, or has the wrong dimensionality

### pylimer_tools.calc.miller_macosko_theory.compute_probability_that_bifunctional_monomer_is_dangling(p_f_b_out: [float](https://docs.python.org/3/builtins/functions.html#float)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Consider a copolymerization of A_f with B_2.
This function computes the probability that a random B_2 unit will be dangling.

Source:
: - Eq. 6.1 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]

* **Parameters:**
  **p_f_b_out** – $P(F_B^{out})$
* **Returns:**
  The probability that a bifunctional monomer is dangling

### pylimer_tools.calc.miller_macosko_theory.compute_probability_that_bifunctional_monomer_is_effective(p_f_b_out: [float](https://docs.python.org/3/builtins/functions.html#float)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Consider a copolymerization of A_f with B_2.
This function computes the probability that a random B_2 unit will be effective.

* **Parameters:**
  **p_f_b_out** – $P(F_B^{out})$
* **Returns:**
  The probability that a bifunctional monomer is effective

### pylimer_tools.calc.miller_macosko_theory.compute_probability_that_crosslink_is_dangling(functionality_of_monomer: [int](https://docs.python.org/3/builtins/functions.html#int), p_f_a_out: [float](https://docs.python.org/3/builtins/functions.html#float)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Consider a copolymerization of A_f with B_2.
This function computes the probability that a random A_f unit will be dangling (pendant).
This is equal to the probability that only one of the arms is attached to the gel.

Source:
: - Eq. 6.2 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]

* **Parameters:**
  * **functionality_of_monomer** – f
  * **p_f_a_out** – $P(F_A^{out})$
* **Returns:**
  The probability that a crosslink is dangling

### pylimer_tools.calc.miller_macosko_theory.compute_probability_that_crosslink_is_effective(functionality_of_monomer: [int](https://docs.python.org/3/builtins/functions.html#int), expected_degree_of_effect: [int](https://docs.python.org/3/builtins/functions.html#int), p_f_a_out: [float](https://docs.python.org/3/builtins/functions.html#float)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the probability that an Af, monomer will be an effective crosslink of exactly degree m

$P(X_m^f) = \binom{f}{m} [P(F_A^{out})]^{f-m}[1-P(F_A^{out})]^m$

Source:
: - Eq. 45 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]

* **Parameters:**
  * **functionality_of_monomer** – f
  * **expected_degree_of_effect** – m
  * **p_f_a_out** – $P(F_A^{out})$
* **Returns:**
  The probability that a crosslink is effective

### pylimer_tools.calc.miller_macosko_theory.compute_probability_that_crosslink_with_degree_is_dangling(functionality_of_monomer: [int](https://docs.python.org/3/builtins/functions.html#int), degree_of_ineffectiveness: [int](https://docs.python.org/3/builtins/functions.html#int), p_f_a_out: [float](https://docs.python.org/3/builtins/functions.html#float)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Consider a copolymerization of A_f with B_2.
This function computes the probability that a random A_f unit will have i pendant arms.

Source:
: - Eq. 6.3 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]

* **Parameters:**
  * **functionality_of_monomer** – f
  * **degree_of_ineffectiveness** – i
  * **p_f_a_out** – $P(F_A^{out})$
* **Returns:**
  The probability that a crosslink with degree is dangling

### pylimer_tools.calc.miller_macosko_theory.compute_trapping_factor(beta: [float](https://docs.python.org/3/builtins/functions.html#float), w_bifunctional: [float](https://docs.python.org/3/builtins/functions.html#float) = 1.0) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the Langley trapping factor $T_e = p_{el}^2$, i.e., the probability that
all four paths leading away from an entanglement of two strands lead to the infinite network,

$$
T_e = \left[w_{B_2} (1 - P(F_B^{out}))^2\right]^2

$$

Literature:
: - Langley [[Lan68](acknowledgements.html.md#id22)]
  - Eqs. 53 and 55 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]
  - Eqs. 21 and 22 in Gusev and Schwarz [[GS22](acknowledgements.html.md#id21)]

Without monofunctional strands, $1 - P(F_B^{out}) = (1 - P(F_A^{out})) / p_A$ for any $r$.
The prefactor $1 / (rp)$ in Eq. 14 of Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)] is a misprint of $1 / p$.

* **Parameters:**
  * **beta** – $P(F_b^{out})$, see [`compute_miller_macosko_probabilities()`](#pylimer_tools.calc.miller_macosko_theory.compute_miller_macosko_probabilities)
  * **w_bifunctional** – The weight fraction of the bifunctional strands $w_{B_2}$ among all strands, see
    [`compute_weight_fractions()`](#pylimer_tools.calc.stoichiometric_relationships.compute_weight_fractions).
    Entanglements with monofunctional strands are never trapped. The default of 1.0 is
    only correct if there are none, since they cannot be inferred from `beta`.
* **Returns:**
  The Langley trapping factor

### pylimer_tools.calc.miller_macosko_theory.compute_weight_fraction_of_backbone(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, functionality_per_type: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, weight_fractions: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, r: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, p: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the weight fraction of the backbone (elastically effective) strands in an infinite network

Source:
: - Eq. 6.6 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]

The mass of a crosslinker is assumed to be in its arms, $M_A = M_{A_f} / f$.

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The type of the junctions/crosslinkers to select them in the network
  * **functionality_per_type** – a dictionary with key: atom type, and value: functionality atoms with this type.
  * **weight_fractions** – a dictionary with the weight fraction of each type of atom
  * **r** – The stoichiometric imbalance
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2. Defaults to 1.0 if `network` is not specified,
    otherwise inferred from `network`.
* **Returns:**
  $\Phi_{el} = w_e$: weight fraction of network backbone

### pylimer_tools.calc.miller_macosko_theory.compute_weight_fraction_of_dangling_chains(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, functionality_per_type: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, weight_fractions: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, r: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, p: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the weight fraction of dangling (pendant) strands in infinite network

Source:
: - Eq. 6.4 in Miller *et al.* [[MVM79](acknowledgements.html.md#id16)]
  - Eq. 23 in Gusev and Schwarz [[GS22](acknowledgements.html.md#id21)] (for the strands only)

The mass of a crosslinker is assumed to be in its arms, $M_A = M_{A_f} / f$.

* **Parameters:**
  * **network** – The network to compute the weight fraction for
  * **crosslinker_type** – The atom type to use to split the molecules
  * **functionality_per_type** – a dictionary with key: type, and value: functionality of this atom type.
  * **weight_fractions** – a dictionary with the weight fraction of each type of atom
  * **r** – The stoichiometric imbalance
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2. Defaults to 1.0 if `network` is not specified,
    otherwise inferred from `network`.
* **Returns:**
  weightFraction $\Phi_d = w_p$: weightDangling/weightTotal

### pylimer_tools.calc.miller_macosko_theory.compute_weight_fraction_of_soluble_material(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, functionality_per_type: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, weight_fractions: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, r: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, p: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the weight fraction of soluble material by MMT.

Source:
: - Eq. 39 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]
  - Eq. A1 in Patel *et al.* [[PMC+92](acknowledgements.html.md#id14)] (with monofunctional chains)
  - Aoyama *et al.* [[AYU21](acknowledgements.html.md#id13)]

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The type of the junctions/crosslinkers to select them in the network
  * **weight_fractions** – a dictionary with key: type, and value: weight fraction of type.
    Pass if you want to omit the network.
  * **functionality_per_type** – a dictionary with key: type, and value: functionality of this atom type.
    See: [`determine_functionality_per_type()`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.determine_functionality_per_type).
  * **r** – The stoichiometric imbalance
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2. Defaults to 1.0 if `network` is not specified,
    otherwise inferred from `network`.
* **Returns:**
  $W_{sol}$ (float): The weight fraction of soluble material according to MMT.

### pylimer_tools.calc.miller_macosko_theory.compute_weight_fraction_of_soluble_material_from_weight_fractions(r: [float](https://docs.python.org/3/builtins/functions.html#float), p: [float](https://docs.python.org/3/builtins/functions.html#float), f: [int](https://docs.python.org/3/builtins/functions.html#int), w_f: [float](https://docs.python.org/3/builtins/functions.html#float), w_g: [float](https://docs.python.org/3/builtins/functions.html#float), g: [int](https://docs.python.org/3/builtins/functions.html#int) = 2) → [float](https://docs.python.org/3/builtins/functions.html#float)

Use MMT to compute the weight fraction of soluble material using

$$
W_{sol} = w_{A_f} P(F_A^{out})^f + w_{B_g} [rpP(F_A^{out})^{f-1}+1-rp]^g

$$

* **Parameters:**
  * **r** – The stoichiometric imbalance
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$
  * **f** – The functionality of the the crosslinker
  * **w_f** – The weight fraction of the crosslinkers
  * **w_g** – The weight fraction of ordinary chains
  * **g** – The functionality of the ordinary chains. Only bifunctional chains are supported,
    since $P(F_A^{out})$ depends on it.
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If `g` is not 2

### pylimer_tools.calc.miller_macosko_theory.predict_gelation_point(r: [float](https://docs.python.org/3/builtins/functions.html#float), f: [int](https://docs.python.org/3/builtins/functions.html#int), b2: [float](https://docs.python.org/3/builtins/functions.html#float) = 1.0) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the gelation point $p_{gel}$ as theoretically predicted
(gelation point = critical crosslinker conversion for gelation)

Source:
: - Eq. 41 in Macosko and Miller [[MM76a](acknowledgements.html.md#id5)] (with $g_e - 1 = b_2$)
  - Eq. 27 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)]
  - Venkataraman *et al.* [[VCC+89](acknowledgements.html.md#id19)]

* **Parameters:**
  * **r** – The stoichiometric imbalance of reactants (see: [`compute_stoichiometric_imbalance()`](#pylimer_tools.calc.structure_analysis.compute_stoichiometric_imbalance))
  * **f** – functionality of the crosslinkers
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2
* **Returns:**
  p_gel: The critical crosslinker conversion $p_A$ for gelation, or `math.inf` if gelation
  is impossible, i.e., if it would require more than the maximum conversion $\min(1, 1/r)$
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If `b2` is not in [0, 1]

### pylimer_tools.calc.miller_macosko_theory.predict_maximum_p(r: [float](https://docs.python.org/3/builtins/functions.html#float), f: [int](https://docs.python.org/3/builtins/functions.html#int), b2: [float](https://docs.python.org/3/builtins/functions.html#float) = 1.0) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the maximum crosslinker conversion $p_A$ possible given a stoichiometric imbalance,
$\min(1, 1/r)$.

* **Parameters:**
  * **r** – The stoichiometric imbalance of reactants (see: [`compute_stoichiometric_imbalance()`](#pylimer_tools.calc.structure_analysis.compute_stoichiometric_imbalance))
  * **f** – functionality of the crosslinkers
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2. Since r already includes the number of active sites, this argument
    is not necessary.
* **Returns:**
  p_max: The maximum crosslinker conversion possible
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If `r` is negative or `f` is not positive

### pylimer_tools.calc.miller_macosko_theory.predict_number_density_of_junction_points(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, functionality_per_type: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, r: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, p: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, crosslinker_number_density: [float](https://docs.python.org/3/builtins/functions.html#float) | [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float) | [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Compute the number density of elastically effective junction points using MMT,
$\mu = [A_f]_0 \sum_{m=3}^{f} P(X_{m,f})$.

Source:
: - Eq. 45 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)] (for $P(X_{m,f})$)
  - Eq. 49 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)], Eq. 20 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]
  - Aoyama *et al.* [[AYU21](acknowledgements.html.md#id13)] (see supporting information for the formulae for f = 3 and f = 4)

* **Parameters:**
  * **network** – The network to compute the number density for
  * **crosslinker_type** – The atom type to use to split the molecules
  * **functionality_per_type** – a dictionary with key: type, and value: functionality of this atom type.
  * **r** – The stoichiometric imbalance. Optional if network is specified
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$. Optional if network is specified
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2. Defaults to 1.0 if `network` is not specified,
    otherwise inferred from `network`.
  * **crosslinker_number_density** – The initial number density of crosslinkers $[A_f]_0$.
    If `None`, the number of crosslinkers per volume of the `network`.
* **Returns:**
  mu: The predicted number density of junction points, in the units of `crosslinker_number_density`

### pylimer_tools.calc.miller_macosko_theory.predict_number_density_of_network_strands(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, functionality_per_type: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, r: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, p: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, crosslinker_number_density: [float](https://docs.python.org/3/builtins/functions.html#float) | [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float) | [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Compute the number density of elastically effective network strands using MMT,
$\nu = [A_f]_0 \sum_{m=3}^{f} \frac{m}{2} P(X_{m,f})$.

Source:
: - Eq. 45 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)] (for $P(X_{m,f})$)
  - Eq. 19 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]
  - Aoyama *et al.* [[AYU21](acknowledgements.html.md#id13)] (see supporting information for the formulae for f = 3 and f = 4)

#### NOTE
Eq. 51 in Miller and Macosko [[MM76b](acknowledgements.html.md#id6)] weights with $(m - 2)/2$ instead, i.e., it is
$\nu - \mu$, the difference to
[`predict_number_density_of_junction_points()`](#pylimer_tools.calc.miller_macosko_theory.predict_number_density_of_junction_points).

* **Parameters:**
  * **network** – The network to compute the number density for
  * **crosslinker_type** – The atom type to use to split the molecules
  * **functionality_per_type** – a dictionary with key: type, and value: functionality of this atom type.
  * **r** – The stoichiometric imbalance. Optional if network is specified
  * **p** – The crosslinker conversion $p_A \in [0, \min(1, 1/r)]$. Optional if network is specified
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2. Defaults to 1.0 if `network` is not specified,
    otherwise inferred from `network`.
  * **crosslinker_number_density** – The initial number density of crosslinkers $[A_f]_0$.
    If `None`, the number of crosslinkers per volume of the `network`.
* **Returns:**
  nu: The predicted number density of network strands, in the units of `crosslinker_number_density`

### pylimer_tools.calc.miller_macosko_theory.predict_p_from_w_sol(w_sol: [float](https://docs.python.org/3/builtins/functions.html#float), network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, functionality_per_type: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, weight_fractions: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, r: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the crosslinker conversion $p_A$ based on the weight fraction of soluble material.

* **Parameters:**
  * **w_sol** – The weight fraction of soluble material
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The type of the junctions/crosslinkers to select them in the network
  * **functionality_per_type** – a dictionary with key: type, and value: functionality of this atom type
  * **weight_fractions** – a dictionary with the weight fraction of each type of atom
  * **r** – The stoichiometric imbalance
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites
    in a mixture of B1 and B2. Defaults to 1.0 if `network` is not specified,
    otherwise inferred from `network`.
* **Returns:**
  The crosslinker conversion $p_A$
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If gelation is not possible, or no conversion leads to `w_sol`. The latter happens
  for measurements below the soluble fraction at the maximum conversion;
  Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)] use the maximum conversion for these.

### pylimer_tools.calc.miller_macosko_theory.predict_shear_modulus(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, `*`, g_e_1: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, unit_style: [None](https://docs.python.org/3/builtins/constants.html#None) | [UnitStyle](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyle) = None, crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, r: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, p: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, f: [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, nu: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, temperature: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, functionality_per_type: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, w_bifunctional: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Predict the shear modulus using MMT Analysis.

Source:
: - Eqs. 12, 18, 21 and 22 in Gusev and Schwarz [[GS22](acknowledgements.html.md#id21)]
  - Eq. 1 in Tsimouri *et al.* [[TSBG24](acknowledgements.html.md#id23)]

For the parameters, see [`compute_modulus_decomposition()`](#pylimer_tools.calc.miller_macosko_theory.compute_modulus_decomposition).

* **Parameters:**
  **w_bifunctional** – The weight fraction of the bifunctional strands among all strands, see
  [`compute_trapping_factor()`](#pylimer_tools.calc.miller_macosko_theory.compute_trapping_factor). By default inferred from
  `network`, or, if that is not specified, from `b2` for strands of equal molar mass.
* **Returns:**
  G: The predicted shear modulus, in MPa

```rst
- Support more than one crosslinker type (as is supported by original formula)

Todo
```

## pylimer_tools.calc.stoichiometric_relationships module

Module for calculating stoichiometric relationships in polymer networks.

In particular, it helps to work with the parameter b2, which is the mole fraction
of reactive sites in B2 among all reactive sites in a mixture of B1 and B2.

### *class* pylimer_tools.calc.stoichiometric_relationships.StrandFractions(bifunctional: [float](https://docs.python.org/3/builtins/functions.html#float), monofunctional: [float](https://docs.python.org/3/builtins/functions.html#float))

Bases: [`NamedTuple`](https://docs.python.org/3/library/typing.html#typing.NamedTuple)

Fractions of the bifunctional and monofunctional strands. They add up to one.

Create new instance of StrandFractions(bifunctional, monofunctional)

#### bifunctional *: [float](https://docs.python.org/3/builtins/functions.html#float)*

Fraction of the bifunctional ($B_2$) strands

#### monofunctional *: [float](https://docs.python.org/3/builtins/functions.html#float)*

Fraction of the monofunctional ($B_1$) strands

### pylimer_tools.calc.stoichiometric_relationships.compute_number_fractions(b2: [float](https://docs.python.org/3/builtins/functions.html#float) = 1.0) → [StrandFractions](#pylimer_tools.calc.stoichiometric_relationships.StrandFractions)

Compute the number fractions of bifunctional and monofunctional strands.

From $b_2 = 2 n_{B_2} / (n_{B_1} + 2 n_{B_2})$ follows
$x_{B_2} = n_{B_2} / (n_{B_1} + n_{B_2}) = b_2 / (2 - b_2)$.

* **Parameters:**
  **b2** – The mole fraction of reactive sites in B2 among all reactive sites in a mixture of B1 and B2
* **Returns:**
  The number fractions (x_bifunctional, x_monofunctional)
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If b2 is not in [0, 1]

### pylimer_tools.calc.stoichiometric_relationships.compute_strand_number_density(mw_bifunctional: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), density: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), mw_monofunctional: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) = 1.0) → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Compute the number of strands per volume of the polymer network,

$$
\nu = \frac{\rho N_A}{\langle M \rangle_n}
= \frac{\rho N_A}{x_{B_2} M_{B_2} + x_{B_1} M_{B_1}}

$$

with the number fractions $x$ of the strands. The mass of the crosslinkers is neglected.

* **Parameters:**
  * **mw_bifunctional** – The molecular weight of the bifunctional strands, in [mass]/[substance]
  * **density** – The mass density of the polymer network
  * **mw_monofunctional** – The molecular weight of the monofunctional strands. None if not present
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites in a mixture of B1 and B2
* **Returns:**
  The number density of all strands ($B_2$ and $B_1$), in 1/nm^3
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If a parameter is out of range or has the wrong dimensionality

### pylimer_tools.calc.stoichiometric_relationships.compute_weight_fractions(mw_bifunctional: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), mw_monofunctional: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, b2: [float](https://docs.python.org/3/builtins/functions.html#float) = 1.0) → [StrandFractions](#pylimer_tools.calc.stoichiometric_relationships.StrandFractions)

Compute the weight fractions of bifunctional and monofunctional strands.

* **Parameters:**
  * **mw_bifunctional** – The molecular weight of the bifunctional strands, in [mass]/[substance]
  * **mw_monofunctional** – The molecular weight of the monofunctional strands. None if not present
  * **b2** – The mole fraction of reactive sites in B2 among all reactive sites in a mixture of B1 and B2
* **Returns:**
  The weight fractions (w_bifunctional, w_monofunctional)
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If a parameter is out of range or has the wrong dimensionality

## pylimer_tools.calc.structure_analysis module

This module provides functions to compute various quantities related to polymer networks from their structure.

#### NOTE
Two quantities are commonly called $p$. With $N_A$ reactive sites on
the crosslinkers, $N_B$ on the strands, and $r = N_A / N_B$
([`compute_stoichiometric_imbalance()`](#pylimer_tools.calc.structure_analysis.compute_stoichiometric_imbalance)):

- The crosslinker conversion $p_A$ ([`compute_crosslinker_conversion()`](#pylimer_tools.calc.structure_analysis.compute_crosslinker_conversion)) is the
  fraction of the crosslinker sites that have reacted. It cannot exceed $\min(1, 1/r)$.
  This is the $p$ of [`pylimer_tools.calc.miller_macosko_theory`](#module-pylimer_tools.calc.miller_macosko_theory).
- The extent of reaction ([`compute_extent_of_reaction()`](#pylimer_tools.calc.structure_analysis.compute_extent_of_reaction)) is the fraction of the sites of
  the minority species that have reacted, i.e.,
  $\max(p_A, p_B) = p_A \max(1, r)$ with $p_B = r p_A$. It reaches 1 for any $r$.

They are equal for $r \leq 1$ only, as long as crosslinkers do not bond to each other directly.

### pylimer_tools.calc.structure_analysis.compute_crosslinker_conversion(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, f: [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, functionality_per_type: Mapping[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the crosslinker conversion $p_A$
(actual functionality of the crosslinkers divided by their target functionality).

This is the $p$ of the functions in [`pylimer_tools.calc.miller_macosko_theory`](#module-pylimer_tools.calc.miller_macosko_theory).
With an excess of crosslinkers ($r > 1$), it cannot exceed $1/r$, in contrast to
the extent of reaction, see [`compute_extent_of_reaction()`](#pylimer_tools.calc.structure_analysis.compute_extent_of_reaction).

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The type of the junctions/crosslinkers to select them in the network
  * **f** – The (target) functionality of the crosslinkers
  * **functionality_per_type** – A dictionary with key: type, and value: (target) functionality of this atom type
* **Returns:**
  The (mean) crosslinker conversion
* **Return type:**
  [float](https://docs.python.org/3/builtins/functions.html#float)

### pylimer_tools.calc.structure_analysis.compute_effective_crosslinker_functionalities(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[int](https://docs.python.org/3/builtins/functions.html#int)]

Compute the functionality of every crosslinker in the network

Bonds of a crosslinker with itself are not counted, parallel bonds are counted individually, consistent with
[`pylimer_tools_cpp.Universe.determine_effective_functionality_per_type()`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.determine_effective_functionality_per_type)
(see the definition of functionality in the nomenclature).

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The type of the junctions/crosslinkers to select them in the network
* **Returns:**
  The functionality of every crosslinker
* **Return type:**
  [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[int](https://docs.python.org/3/builtins/functions.html#int)]

### pylimer_tools.calc.structure_analysis.compute_effective_crosslinker_functionality(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the mean crosslinker functionality

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The type of the junctions/crosslinkers to select them in the network
* **Returns:**
  The (mean) effective crosslinker functionality
* **Return type:**
  [float](https://docs.python.org/3/builtins/functions.html#float)

### pylimer_tools.calc.structure_analysis.compute_end_to_end_vectors(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), npt.NDArray[np.float64]]

Compute the end-to-end vector of each strand between two crosslinkers.

The vectors are the sum of the bond vectors along the strand, which requires
all bonds (but not the strands) to be shorter than half the box.
Primary loops are included. Their vector is zero,
unless they wind around the periodic box. Dangling and free chains are not.

The vectors point from the crosslinker with the lower ID to the other one.
Primary loops are walked starting with the neighbour of the crosslinker
that has the lower atom ID. This keeps the directions consistent between timesteps.

* **Parameters:**
  * **network** ([*Universe*](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)) – The polymer network to do the computation for
  * **crosslinker_type** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – The atom type to compute the in-between vectors for
* **Returns:**
  a dictionary with key: the sorted IDs of all atoms of the strand, joined by “-”
  (see [`pylimer_tools_cpp.Molecule.get_key()`](api/pylimer_tools_cpp.Molecule.html.md#pylimer_tools_cpp.Molecule.get_key)), and value: The end-to-end vector.
  Parallel strands without beads have the same atoms; from the second one on,
  “#2”, “#3”, … is appended to their key.
* **Return type:**
  [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [numpy.ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)]

### pylimer_tools.calc.structure_analysis.compute_extent_of_reaction(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, functionality_per_type: Mapping[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None, ignore_types: Sequence[[int](https://docs.python.org/3/builtins/functions.html#int)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the extent of the polymerization reaction
(nr. of formed bonds in reaction / max. nr. of bonds formable), i.e.,
the conversion of the minority species, $\max(p_A, p_B)$.

#### NOTE
- This is not the $p$ of the functions in [`pylimer_tools.calc.miller_macosko_theory`](#module-pylimer_tools.calc.miller_macosko_theory):
  those expect the crosslinker conversion $p_A$, see [`compute_crosslinker_conversion()`](#pylimer_tools.calc.structure_analysis.compute_crosslinker_conversion),
  which is smaller by the factor $r$ if there is an excess of crosslinkers ($r > 1$).
- if your system has a non-integer number of possible bonds (e.g. one site non-bonded),
  this will not be rounded/respected in any way
- Monofunctional ($B_1$) and solvent ($B_0$) chains are accounted for
  using `functionality_per_type` or inferred from crosslinker attachments;
  you can also use `ignore_types` to explicitly exclude atom types.
- if you have multiple crosslinker types, be sure to replace them by one type only

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The atom type of crosslinker beads
  * **functionality_per_type** – A dictionary with key: type, and value: functionality of this atom type.
    If None: will infer chain functionalities from the network.
  * **ignore_types** – A sequence of integers, the types to ignore (e.g. solvent atom types)
* **Returns:**
  The extent of reaction
* **Return type:**
  [float](https://docs.python.org/3/builtins/functions.html#float)

### pylimer_tools.calc.structure_analysis.compute_fraction_of_bifunctional_reactive_sites(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, functionality_per_type: Mapping[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the mole fraction of reactive sites in B2
among all reactive sites in a mixture of B1 and B2.
Uses the network to detect monofunctional and solvent chains,
and then counts the monofunctional and bifunctional ones.

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The atom type of crosslinker beads
  * **functionality_per_type** – A dictionary with key: type, and value: functionality of this atom type
* **Returns:**
  The mole fraction of reactive sites in B2 among all reactive sites in a mixture of B1 and B2
* **Return type:**
  [float](https://docs.python.org/3/builtins/functions.html#float)

### pylimer_tools.calc.structure_analysis.compute_mean_end_to_end_distances(networks: Sequence[[Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)], crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [float](https://docs.python.org/3/builtins/functions.html#float)]

Compute the norm of the mean end-to-end vector of each strand between two crosslinkers.

* **Parameters:**
  * **networks** (*Sequence* *[*[*Universe*](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) *]*) – The different configurations of the polymer network to do the computation for
  * **crosslinker_type** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – The atom type to compute the in-between vectors for
* **Returns:**
  a dictionary with the same keys as [`compute_end_to_end_vectors()`](#pylimer_tools.calc.structure_analysis.compute_end_to_end_vectors),
  and value: The norm of the mean end-to-end vector (not the mean of the norms)
* **Return type:**
  [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [float](https://docs.python.org/3/builtins/functions.html#float)]

### pylimer_tools.calc.structure_analysis.compute_mean_end_to_end_vectors(networks: Sequence[[Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)], crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), npt.NDArray[np.float64]]

Compute the mean end-to-end vector of each strand between two crosslinkers
over several configurations, e.g., the frames of a trajectory.

* **Parameters:**
  * **networks** (*Sequence* *[*[*Universe*](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) *]*) – The different configurations of the polymer network to do the computation for
  * **crosslinker_type** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – The atom type to compute the in-between vectors for
* **Returns:**
  a dictionary with the same keys as [`compute_end_to_end_vectors()`](#pylimer_tools.calc.structure_analysis.compute_end_to_end_vectors),
  and value: The mean end-to-end vector
* **Return type:**
  [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [numpy.ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)]
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If the strands are not the same in all configurations

### pylimer_tools.calc.structure_analysis.compute_stoichiometric_imbalance(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, functionality_per_type: Mapping[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None, ignore_types: Sequence[[int](https://docs.python.org/3/builtins/functions.html#int)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None, effective: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the stoichiometric imbalance
( nr. of bonds formable of crosslinker / (nr. of bonds formable of precursor chains) )

r > 1 means an excess of crosslinkers, whereas r = 0 implies that there are not crosslinkers in the network.

#### NOTE
- if your system has a non-integer number of possible bonds (e.g. one site non-bonded),
  this will not be rounded/respected in any way.
- Only one type of crosslinker is supported.
- Monofunctional ($B_1$) and solvent ($B_0$) chains are accounted for
  using `functionality_per_type` or inferred from crosslinker attachments;
  you can also use `ignore_types` to explicitly exclude atom types.

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The type of the junctions/crosslinkers to select them in the network
  * **functionality_per_type** – A dictionary with key: type, and value: functionality of this atom type.
    If None: will infer chain functionalities from the network.
  * **ignore_types** – A sequence of integers, the types to ignore for the imbalance (e.g. solvent atom types)
  * **effective** – Whether to use the effective functionality (if crosslinker functionality is not passed)
    or the maximum functionality of the crosslinkers.
* **Returns:**
  The stoichiometric imbalance. If the network is empty, or no crosslinkers are present 0. is returned.
* **Return type:**
  [float](https://docs.python.org/3/builtins/functions.html#float)

### pylimer_tools.calc.structure_analysis.compute_weight_fractions(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)

Compute the weight fractions of each atom type in the network.
Kept for compatibility reasons; just call
[`pylimer_tools_cpp.Universe.compute_weight_fractions()`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.compute_weight_fractions) instead.

* **Parameters:**
  **network** – The polymer network to do the computation for
* **Returns:**
  Using the type i as a key, this dict contains the weight fractions ($\frac{W_i}{W_{tot}}$)
* **Return type:**
  [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)

### pylimer_tools.calc.structure_analysis.count_strands_by_functionality(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, functionality_per_type: Mapping[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None, ignore_types: Sequence[[int](https://docs.python.org/3/builtins/functions.html#int)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

Count precursor strands (after splitting at `crosslinker_type`) grouped by
their reactive functionality (e.g. `0` for solvent, `1` for $B_1$,
`2` for $B_2$).

* **Parameters:**
  * **network** – The polymer network to analyze
  * **crosslinker_type** – The atom type of crosslinker beads
  * **functionality_per_type** – Optional mapping from atom type to functionality
  * **ignore_types** – Optional sequence of atom types to treat as non-reactive (functionality 0)
* **Returns:**
  Dictionary mapping strand functionality to number of strands
* **Return type:**
  [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

### pylimer_tools.calc.structure_analysis.determine_chain_functionality_per_type(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

Determine the reactive chain functionality for each atom type in the network.

Unlike [`pylimer_tools_cpp.Universe.determine_functionality_per_type()`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.determine_functionality_per_type), which
returns the maximum vertex degree per atom type (and therefore reports `2` for
internal beads of multi-bead monofunctional and solvent chains), this function
infers non-crosslinker chain functionalities from the maximum number of bonds
to crosslinker atoms observed across chains of each atom type:

- `crosslinker_type`: maximum vertex degree of crosslinker atoms ($f$)
- bifunctional ($B_2$) chain types: `2` (up to 2 crosslinker bonds per chain)
- monofunctional ($B_1$) chain types: `1` (at most 1 crosslinker bond per chain)
- solvent ($B_0$) chain types: `0` (no crosslinker bonds)

If no bonds between crosslinkers and non-crosslinker chains exist anywhere in the
network (completely unreacted system), non-crosslinker atom types default to `2`.

#### NOTE
- Each chain species ($B_2$, $B_1$, $B_0$) is assumed to have
  distinct atom type(s) representing the chain’s reactive functionality (rather
  than sharing interior backbone atom types across species or using distinct
  per-bead end-cap types).
- Because functionalities are inferred from *observed* attachments in `network`,
  partially reacted / low-conversion networks in which no chain or crosslinker of a
  given type has yet formed its maximum number of bonds will underestimate that
  type’s target functionality; pass `functionality_per_type` explicitly in those
  cases.

* **Parameters:**
  * **network** – The polymer network to analyze
  * **crosslinker_type** – The atom type of crosslinker beads
* **Returns:**
  Dictionary mapping atom type to its chain/crosslinker functionality
* **Return type:**
  [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

### pylimer_tools.calc.structure_analysis.measure_lower_bound_weight_fraction_of_soluble_material(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, rel_tol: [float](https://docs.python.org/3/builtins/functions.html#float) = 0.75, abs_tol: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute a lower bound on the weight fraction of soluble material by counting.
This is ones as such: only clusters, which do not contain loops and are smaller than the rel_tol of the biggest,
are counted as soluble

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **crosslinker_type** – The type of the junctions/crosslinkers to select them in the network (kept for backward compatibility)
  * **rel_tol** – The fraction of the maximum weight that counts as soluble. Ignored if abs_tol is specified
  * **abs_tol** – The weight from which on a component is not soluble anymore
* **Returns:**
  The weight fraction of soluble material as counted. 0 for an empty network
* **Return type:**
  [float](https://docs.python.org/3/builtins/functions.html#float)

### pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_backbone(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2, rel_tol: [float](https://docs.python.org/3/builtins/functions.html#float) = 0.5, abs_tol: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the weight fraction of network backbone in infinite network,
i.e., of everything that is neither dangling nor soluble.

Dangling chains of soluble clusters are subtracted only once.

* **Parameters:**
  * **network** – The network to compute the weight fraction for
  * **crosslinker_type** – The atom type to use to split the molecules
  * **rel_tol** – The fraction of the maximum cluster weight that counts as soluble. Ignored if abs_tol is specified
  * **abs_tol** – The weight from which on a cluster is not soluble anymore
* **Returns:**
  The weight fraction, between 0 and 1. 0 for an empty network, 1 if the total weight is 0
* **Return type:**
  [float](https://docs.python.org/3/builtins/functions.html#float)

#### SEE ALSO
- [`pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_dangling_chains()`](#pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_dangling_chains)
- [`pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_soluble_material()`](#pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_soluble_material)

### pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_dangling_chains(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [int](https://docs.python.org/3/builtins/functions.html#int) = 2) → [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[float](https://docs.python.org/3/builtins/functions.html#float), [float](https://docs.python.org/3/builtins/functions.html#float)]

Compute the weight fraction of dangling strands in infinite network

#### NOTE
Currently, only primary dangling chains are taken into account.
There are other methods that incorporate more.
The crosslinker of a dangling chain counts as dangling.
Dangling chains of soluble clusters are included.

* **Parameters:**
  * **network** – The network to compute the weight fraction for
  * **crosslinker_type** – The atom type to use to split the molecules
* **Returns:**
  A tuple containing (weightDangling/weightTotal, numDangling/numTotal)
* **Return type:**
  Tuple[[float](https://docs.python.org/3/builtins/functions.html#float), [float](https://docs.python.org/3/builtins/functions.html#float)]

### pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_soluble_material(network: [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), rel_tol: [float](https://docs.python.org/3/builtins/functions.html#float) = 0.5, abs_tol: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the weight fraction of soluble material by counting.
Effectively, this method counts the weight of clusters
that have a weight less than a certain fraction of the total weight.

* **Parameters:**
  * **network** – The polymer network to do the computation for
  * **rel_tol** – The fraction of the maximum weight that counts as soluble. Ignored if abs_tol is specified
  * **abs_tol** – The weight from which on a component is not soluble anymore
* **Returns:**
  The weight fraction of soluble material as counted. 0 for an empty network
* **Return type:**
  [float](https://docs.python.org/3/builtins/functions.html#float)

## Module contents

Theoretical predictions and structure analysis for polymer networks.

- [`miller_macosko_theory`](#module-pylimer_tools.calc.miller_macosko_theory): predictions from Miller–Macosko theory
- [`miller_macosko_generalizations`](#module-pylimer_tools.calc.miller_macosko_generalizations): its extensions to mixtures, molar masses, and unequal reactivity
- [`stoichiometric_relationships`](#module-pylimer_tools.calc.stoichiometric_relationships): conversions between mixture compositions
- [`structure_analysis`](#module-pylimer_tools.calc.structure_analysis): measurements on a [`Universe`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)
