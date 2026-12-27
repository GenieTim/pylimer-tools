.. _miller_macosko_theory:

Miller–Macosko Theory: Published Equations & Misprints
======================================================

This page tells which function reproduces which equation of the original publications on the
Miller–Macosko theory (MMT), how to translate the systems they describe into the parameters used here,
and which of the printed equations are wrong.
See :doc:`/auto_examples/structure_analysis/plot_miller_macosko_literature` for worked examples,
and :ref:`nomenclature_stoichiometry` for the definitions of :math:`r`, :math:`p` and :math:`b_2`.
In short, :math:`p` is always the conversion of the crosslinkers' sites, :math:`p_B = r p`.

Below, ``mmt`` is :mod:`pylimer_tools.calc.miller_macosko_theory`, and
``general`` is :mod:`pylimer_tools.calc.miller_macosko_generalizations`.

Which Function Computes What
----------------------------

.. list-table::
   :header-rows: 1
   :widths: 34 36 30

   * - Quantity
     - Function
     - Equations
   * - Gel point
     - ``mmt.predict_gelation_point``, ``general.predict_mixture_gelation_point``
     - 41 in :cite:t:`macosko_new_1976`; 27 in :cite:t:`miller_new_1976a`; 2.1 in :cite:t:`miller_calculation_1979`
   * - :math:`M_n`, :math:`M_w` before the gel point
     - ``general.compute_average_molar_masses``
     - 9, 23, 39, 59 in :cite:t:`macosko_new_1976`; 1.26, 1.29 in :cite:t:`miller_calculation_1979`
   * - :math:`P(F_A^{out})`, :math:`P(F_B^{out})`
     - ``mmt.compute_miller_macosko_probabilities``, ``general.compute_mixture_probabilities``
     - 4–24 in :cite:t:`miller_new_1976a`; 5.2–5.12 in :cite:t:`miller_calculation_1979`;
       19 in :cite:t:`gusev_molecular_2022`; 15 in :cite:t:`tsimouri_comparison_2024`
   * - Soluble fraction
     - ``mmt.compute_weight_fraction_of_soluble_material``, ``general.compute_mixture_soluble_fraction``
     - 38–41 in :cite:t:`miller_new_1976a`; 2 in :cite:t:`tsimouri_comparison_2024`
   * - Conversion from a soluble fraction
     - ``mmt.predict_p_from_w_sol``
     - inverse of 2 in :cite:t:`tsimouri_comparison_2024`
   * - Composition and molar mass of the sol
     - ``general.compute_sol_composition``
     - 5.14–5.28 in :cite:t:`miller_calculation_1979`
   * - Dangling and elastic fractions
     - ``mmt.compute_weight_fraction_of_dangling_chains``, ``mmt.compute_weight_fraction_of_backbone``
     - 6.1–6.6 in :cite:t:`miller_calculation_1979`; 22, 23 in :cite:t:`gusev_molecular_2022`
   * - Effective crosslinks :math:`P(X_{m,f})`, :math:`\mu`, :math:`\nu`
     - ``mmt.compute_probability_that_crosslink_is_effective``,
       ``mmt.predict_number_density_of_junction_points``,
       ``mmt.predict_number_density_of_network_strands``
     - 43–51 in :cite:t:`miller_new_1976a`; 19–21 in :cite:t:`tsimouri_comparison_2024`
   * - Modulus and trapping factor
     - ``mmt.compute_modulus_decomposition``, ``mmt.compute_junction_modulus``,
       ``mmt.compute_entanglement_modulus``, ``mmt.compute_trapping_factor``
     - 52–55 in :cite:t:`miller_new_1976a`; 2, 3, 12, 18–22 in :cite:t:`gusev_molecular_2022`;
       1, 4, 11, 12, 14 in :cite:t:`tsimouri_comparison_2024`
   * - Modulus after extraction of the sol
     - ``mmt.compute_extracted_modulus``
     - 3 in :cite:t:`tsimouri_comparison_2024`
   * - Strands with ends of unequal reactivity
     - ``general.compute_unequal_reactivity_probabilities``,
       ``general.predict_gelation_point_with_unequal_reactivity``
     - 9, 11, 24, 26–31, A4 in :cite:t:`miller_average_1978`, with :math:`a_f = 1`

**Not implemented** are :math:`M_z`, condensates, and chain-growth (addition) polymerization
(:cite:t:`macosko_new_1976`, :cite:t:`miller_new_1976a`); :math:`M_w`, crosslinkers with unequal sites, and further
:math:`A_2` for unequal reactivity (:cite:t:`miller_average_1978`);
the effective functionality of prepolymers, the number of branches, the longest chain, and
:math:`M_{c,w}` (:cite:t:`miller_calculation_1979`).

Translating Other Systems
-------------------------

**Homopolymerization of** :math:`A_f`, in which :math:`A` sites react with each other:
every :math:`A`–:math:`A` bond is a massless, completely reacted :math:`B_2`. Thus, pass ``r=1 / p, p=p``, or, for
mixtures, a species of functionality 2 with an amount of :math:`p / 2` per :math:`A` site.

**Random crosslinking of long chains** (vulcanization), with the number-average number of repeat units per chain
:math:`x_{n,0}` (most probable distribution), a fraction :math:`\rho` of which is crosslinked in pairs:
with :math:`y = \rho (x_{n,0} - 1)`, pass ``r=y / (1 + y), p=1, f=4``. The crosslinked pairs of units are the
crosslinkers, with the weight fraction :math:`\rho`, and the other units take the place of the bifunctional strands.

**Crosslinker mass**: :func:`~pylimer_tools.calc.stoichiometric_relationships.compute_strand_number_density` neglects
the crosslinkers. For short strands, as in :cite:t:`gusev_molecular_2022`, pass the mass
per strand *including* the share of the crosslinkers, :math:`M_{B_2} + 2 r M_{A_f} / f`, as the molecular weight.

**Monofunctional strands and entanglements**: entanglements with monofunctional strands are never trapped, so
:math:`T_e = [w_{B_2} (1 - P(F_B^{out}))^2]^2`, with the weight fraction :math:`w_{B_2}` of the bifunctional strands among
all strands. The functions for the modulus infer it from the network, or, without a network, from :math:`b_2`
*assuming equal molar masses* of the strands. If these differ, pass ``w_bifunctional``, e.g. from
:func:`~pylimer_tools.calc.stoichiometric_relationships.compute_weight_fractions`. It always has to be passed to
``mmt.compute_trapping_factor``.

Misprints in the Publications
-----------------------------

The functions implement the corrected equations. :math:`P` is :math:`P(F_A^{out})`.

.. list-table::
   :header-rows: 1
   :widths: 24 34 42

   * - Equation
     - Printed
     - Correct
   * - Eq. 24 in :cite:t:`miller_new_1976a`, Eq. 5.12 in :cite:t:`miller_calculation_1979`
     - :math:`\dots - \frac{1}{2}`
     - :math:`\dots - \frac{1}{2} - \frac{a_3}{2 a_4}`, the root of Eq. 22
   * - Eq. 40 in :cite:t:`miller_new_1976a`
     - :math:`w_s = P^2 \{1 - \rho [P^2 - 1]\}`
     - :math:`w_s = P^2 \{1 + \rho [P^2 - 1]\}`, i.e., :math:`(1 - \rho) P^2 + \rho P^4`
   * - Eq. 56 in :cite:t:`miller_new_1976a`
     - :math:`\frac{1}{2} P [1 - P]^3`
     - :math:`2 P [1 - P]^3`, from Eqs. 44 and 51
   * - Eq. 5.23 in :cite:t:`miller_calculation_1979`
     - :math:`r_{sol} = p_{A,sol} / p_{B,sol}`
     - :math:`r_{sol} = p_{B,sol} / p_{A,sol}`, from Eq. 1.27
   * - Eq. 6.3 in :cite:t:`miller_calculation_1979`
     - :math:`\binom{f}{i} P^i [1 - P]^{f-1}`
     - :math:`\binom{f}{i} P^i [1 - P]^{f-i}`, otherwise the probabilities do not add up to 1
   * - Eq. 6.5 in :cite:t:`miller_calculation_1979`
     - :math:`6 P^2 [1 - P] + \frac{M_A}{M_{A_f}} P [1 - P]^2`
     - :math:`3 P^2 [1 - P] + 3 \frac{M_A}{M_{A_f}} P [1 - P]^2`, from Eqs. 6.2 to 6.4
   * - Fig. 6 in :cite:t:`miller_calculation_1979`
     - :math:`w_e \approx 0.87` at :math:`p = 0.9`
     - :math:`w_e = 0.723`. The curves match :math:`P(F_B^{out}) = P^2`, i.e., Eq. 5.9 without :math:`p_B`
   * - Eq. 14 in :cite:t:`tsimouri_comparison_2024`
     - :math:`T_e = \left[\frac{1}{r p} (1 - P)\right]^4`
     - :math:`T_e = \left[\frac{1}{p} (1 - P)\right]^4`, from :math:`P = p P(F_B^{out}) + 1 - p`
