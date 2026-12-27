"""
Generalizations of the Miller-Macosko theory beyond :math:`A_f + B_2 + B_1` with equal reactivity:

- mixtures of species with any functionality, :math:`\\sum_i A_{f_i} + \\sum_j B_{g_j}`,
  see :cite:t:`macosko_new_1976` and :cite:t:`miller_new_1976a`,
- average molar masses before the gel point, see :cite:t:`macosko_new_1976`,
- the composition of the sol beyond the gel point, see :cite:t:`miller_calculation_1979`, and
- strands with two ends of unequal reactivity, see :cite:t:`miller_average_1978`.

As in :mod:`~pylimer_tools.calc.miller_macosko_theory`, ``p`` is the conversion :math:`p_A` of the
:math:`A` sites, :math:`A` sites react with :math:`B` sites only, and there are no loops in finite molecules.

.. note::
    The homopolymerization of :math:`A_f`, in which :math:`A` sites react with each other, is
    included: every bond is a massless, completely reacted :math:`B_2`, of which there are
    :math:`p / 2` per :math:`A` site. See :ref:`miller_macosko_theory`.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
import math
from typing import Any, NamedTuple

import pint

from pylimer_tools.calc.miller_macosko_theory import (
    MillerMacoskoProbabilities,
    _limit_gelation_point,
    _solve_recursion,
    _validate_r_and_p,
)


class ReactiveSpecies(NamedTuple):
    """
    A species of molecules with equal numbers of reactive sites.
    """

    #: The number of reactive sites per molecule, at least 1
    functionality: int
    #: The amount of molecules, before the reaction, in any unit common to all species
    amount: float
    #: The number-average molar mass :math:`M_n`, in any unit common to all species
    molar_mass: float | pint.Quantity = 0.0
    #: The weight-average molar mass :math:`M_w`. None if monodisperse
    weight_average_molar_mass: float | pint.Quantity | None = None


class MixtureComposition(NamedTuple):
    """
    A mixture of reactive species, and how far it has reacted.
    """

    #: The species with :math:`A` sites
    a_species: list[ReactiveSpecies]
    #: The species with :math:`B` sites
    b_species: list[ReactiveSpecies]
    #: The conversion of the :math:`A` sites
    p: float


class AverageMolarMasses(NamedTuple):
    """
    Averages of the molar mass, in the units of the molar masses of the species.
    """

    #: The number average :math:`M_n`
    number_average: float | pint.Quantity
    #: The weight average :math:`M_w`
    weight_average: float | pint.Quantity


class UnequalReactivityProbabilities(NamedTuple):
    """
    The state of a network whose strands have a fast and a slow reacting end.
    """

    #: The conversion :math:`q_1` of the fast ends
    q_fast: float
    #: The conversion :math:`q_2` of the slow ends
    q_slow: float
    #: :math:`\alpha = P(F_A^{out})`, looking out from a site of a crosslinker
    p_f_a_out: float
    #: :math:`\beta_1 = P(F_{B^1}^{out})`, looking out from a fast end
    p_f_b_out_fast: float
    #: :math:`\beta_2 = P(F_{B^2}^{out})`, looking out from a slow end
    p_f_b_out_slow: float


def _count_sites(species: Sequence[ReactiveSpecies], name: str) -> float:
    """Validate the species, and count their reactive sites."""
    for s in species:
        if s.functionality < 1 or s.functionality != int(s.functionality):
            raise ValueError(
                f"The functionality of {name} must be integers >= 1, got {s.functionality}."
            )
        if not (s.amount >= 0 and math.isfinite(s.amount)):
            raise ValueError(
                f"The amounts of {name} must be >= 0 and finite, got {s.amount}."
            )
    nr_of_sites = sum(s.functionality * s.amount for s in species)
    if not nr_of_sites > 0:
        raise ValueError(f"There must be reactive sites in {name}.")
    return nr_of_sites


def compute_mixture_stoichiometric_imbalance(
    a_species: Sequence[ReactiveSpecies], b_species: Sequence[ReactiveSpecies]
) -> float:
    """
    Compute the stoichiometric imbalance :math:`r = \\sum_i f_i A_{f_i} / \\sum_j g_j B_{g_j}`.

    Source:
      - Eq. 30 in :cite:t:`macosko_new_1976`

    :param a_species: The species with :math:`A` sites
    :param b_species: The species with :math:`B` sites
    :return: The stoichiometric imbalance r
    """
    return _count_sites(a_species, "a_species") / _count_sites(b_species, "b_species")


def _average_over_sites(
    species: Sequence[ReactiveSpecies], value: Callable[[ReactiveSpecies], Any]
) -> Any:
    """Compute the average of a property of the species, weighted by their reactive sites."""
    return sum(s.functionality * s.amount * value(s) for s in species) / sum(
        s.functionality * s.amount for s in species
    )


def _validate_mixture(
    a_species: Sequence[ReactiveSpecies], b_species: Sequence[ReactiveSpecies], p: float
) -> tuple[float, float]:
    """Validate a mixture and its conversion, and return the conversions of the A and B sites."""
    r = compute_mixture_stoichiometric_imbalance(a_species, b_species)
    p = _validate_r_and_p(r, p, 2)
    return p, min(1.0, r * p)


def predict_mixture_gelation_point(
    a_species: Sequence[ReactiveSpecies], b_species: Sequence[ReactiveSpecies]
) -> float:
    """
    Compute the critical conversion of the :math:`A` sites for gelation,
    :math:`p_{gel} = [r (f_e - 1) (g_e - 1)]^{-1/2}`, with the site-average functionalities
    :math:`f_e = \\sum_i a_{f_i} f_i` and :math:`g_e = \\sum_j b_{g_j} g_j`.

    Source:
      - Eq. 41 in :cite:t:`macosko_new_1976`

    :param a_species: The species with :math:`A` sites
    :param b_species: The species with :math:`B` sites
    :return: The conversion at gelation, or ``math.inf`` if it is more than the maximum of :math:`\\min(1, 1/r)`
    """
    r = compute_mixture_stoichiometric_imbalance(a_species, b_species)
    branching = (
        r
        * _average_over_sites(a_species, lambda s: s.functionality - 1)
        * _average_over_sites(b_species, lambda s: s.functionality - 1)
    )
    if branching <= 0:
        return math.inf
    return _limit_gelation_point(1 / math.sqrt(branching), r)


def compute_mixture_probabilities(
    a_species: Sequence[ReactiveSpecies],
    b_species: Sequence[ReactiveSpecies],
    p: float,
) -> MillerMacoskoProbabilities:
    """
    Compute the probabilities :math:`\\alpha = P(F_A^{out})` and :math:`\\beta = P(F_B^{out})`
    that looking out from a random :math:`A` or :math:`B` site leads to a finite chain,

    .. math::
        \\alpha &= 1 - p_A + p_A \\sum_j b_{g_j} \\beta^{g_j - 1}

        \\beta &= 1 - p_B + p_B \\sum_i a_{f_i} \\alpha^{f_i - 1}

    with the fractions :math:`a_{f_i}`, :math:`b_{g_j}` of the sites that belong to each species.
    A molecule with :math:`f` sites of type :math:`A` is in the sol with probability :math:`\\alpha^f`, and
    is an effective crosslink of degree :math:`m` with the probability given by
    :func:`~pylimer_tools.calc.miller_macosko_theory.compute_probability_that_crosslink_is_effective`.

    Source:
      - Eqs. 17 to 21 in :cite:t:`miller_new_1976a`. In Eq. 24, the closed form for
        :math:`A_4 + A_3 + A_2 + A_1 + B_2`, the term :math:`- a_3 / (2 a_4)` is missing.

    :param a_species: The species with :math:`A` sites
    :param b_species: The species with :math:`B` sites
    :param p: The conversion of the :math:`A` sites, :math:`p_A \\in [0, \\min(1, 1/r)]`
    :return: The probabilities :math:`\\alpha` and :math:`\\beta`
    """
    p, p_b = _validate_mixture(a_species, b_species, p)

    def average_power_sum(species: Sequence[ReactiveSpecies], x: float) -> float:
        """Average (1 - x^(f-1)) / (1 - x), written such that it has no singularity at x = 1."""
        return _average_over_sites(
            species, lambda s: sum(x**k for k in range(int(s.functionality) - 1))
        )

    def look_out(
        partners: Sequence[ReactiveSpecies], conversion: float, p_finite: float
    ) -> float:
        """One step of the recursion. All terms are positive, i.e., small results are accurate, too."""
        p_finite_in = _average_over_sites(
            partners, lambda s: p_finite ** (s.functionality - 1)
        )
        return min(1.0, 1 - conversion + conversion * p_finite_in)

    def compute_beta(alpha: float) -> float:
        return look_out(a_species, p_b, alpha)

    def deflated_recursion(alpha: float) -> float:
        """The recursion after division by (1 - alpha); increases strictly with alpha."""
        return (
            p
            * p_b
            * average_power_sum(a_species, alpha)
            * average_power_sum(b_species, compute_beta(alpha))
            - 1.0
        )

    if deflated_recursion(1.0) <= 0:
        return MillerMacoskoProbabilities(1.0, 1.0)
    if deflated_recursion(0.0) >= 0:
        alpha = 0.0
    else:
        from scipy import optimize

        alpha = float(
            optimize.brentq(deflated_recursion, 0.0, 1.0, xtol=1e-15, maxiter=200)
        )
        # brentq limits the absolute error only; the recursion contracts at its smallest root
        for _ in range(3):
            alpha = look_out(b_species, p, compute_beta(alpha))
    return MillerMacoskoProbabilities(alpha, compute_beta(alpha))


def _keep_soluble(
    species: Sequence[ReactiveSpecies], p_finite: float
) -> list[ReactiveSpecies]:
    """Reduce the amounts to the molecules of which all sites lead to finite chains."""
    return [s._replace(amount=s.amount * p_finite**s.functionality) for s in species]


def compute_sol_composition(
    a_species: Sequence[ReactiveSpecies],
    b_species: Sequence[ReactiveSpecies],
    p: float,
) -> MixtureComposition:
    """
    Compute what the sol consists of, and how far it has reacted.

    The sol is again an ideal, but not gelled mixture. Thus, the result can be used with
    the functions for the pre-gel regime, e.g., with
    :func:`~pylimer_tools.calc.miller_macosko_generalizations.compute_average_molar_masses`.

    Source:
      - Eqs. 5.19 to 5.23 in :cite:t:`miller_calculation_1979`. Eq. 5.23 is a misprint of
        :math:`r_{sol} = p_{B,sol} / p_{A,sol}`.

    :param a_species: The species with :math:`A` sites
    :param b_species: The species with :math:`B` sites
    :param p: The conversion of the :math:`A` sites, :math:`p_A \\in [0, \\min(1, 1/r)]`
    :return: The species in the sol, in the units of the given amounts, and the conversion of their :math:`A` sites
    :raises ValueError: If there is no sol
    """
    p, _ = _validate_mixture(a_species, b_species, p)
    alpha, beta = compute_mixture_probabilities(a_species, b_species, p)
    if alpha <= 0:
        raise ValueError("There is no sol, everything is part of the gel.")
    # probability that a reacted A site leads to a finite chain
    p_f_b_in = _average_over_sites(b_species, lambda s: beta ** (s.functionality - 1))
    return MixtureComposition(
        a_species=_keep_soluble(a_species, alpha),
        b_species=_keep_soluble(b_species, beta),
        p=p * p_f_b_in / alpha,
    )


def _compute_mass(species: Sequence[ReactiveSpecies]) -> Any:
    return sum(s.amount * s.molar_mass for s in species)


def compute_mixture_soluble_fraction(
    a_species: Sequence[ReactiveSpecies],
    b_species: Sequence[ReactiveSpecies],
    p: float,
) -> float:
    """
    Compute the weight fraction of soluble material
    :math:`W_{sol} = \\sum_i w_{A_{f_i}} \\alpha^{f_i} + \\sum_j w_{B_{g_j}} \\beta^{g_j}`.

    Source:
      - Eq. 39 in :cite:t:`miller_new_1976a`

    :param a_species: The species with :math:`A` sites
    :param b_species: The species with :math:`B` sites
    :param p: The conversion of the :math:`A` sites, :math:`p_A \\in [0, \\min(1, 1/r)]`
    :return: The weight fraction of soluble material
    """
    alpha, beta = compute_mixture_probabilities(a_species, b_species, p)
    sol = [*_keep_soluble(a_species, alpha), *_keep_soluble(b_species, beta)]
    fraction = _compute_mass(sol) / _compute_mass([*a_species, *b_species])
    if isinstance(fraction, pint.Quantity):
        fraction = fraction.to("dimensionless").magnitude
    return float(fraction)


def compute_average_molar_masses(
    a_species: Sequence[ReactiveSpecies],
    b_species: Sequence[ReactiveSpecies],
    p: float,
) -> AverageMolarMasses:
    """
    Compute the number- and the weight-average molar mass before the gel point,

    .. math::
        M_n &= \\frac{m}{\\sum_i A_{f_i} + \\sum_j B_{g_j} - p_A N_A}

        M_w &= \\frac{1}{m} \\left[\\sum_i A_{f_i} M_{A_{f_i}}^2 + \\sum_j B_{g_j} M_{B_{g_j}}^2
        + p_A N_A \\frac{p_A (f_e - 1) M_b^2 + p_B (g_e - 1) M_a^2 + 2 M_a M_b}
        {1 - p_A p_B (f_e - 1) (g_e - 1)}\\right]

    with the total mass :math:`m`, the number of :math:`A` sites :math:`N_A`, and the averages over the sites
    of the functionalities (:math:`f_e`, :math:`g_e`) and molar masses (:math:`M_a`, :math:`M_b`).
    For polydisperse species, :math:`M^2` is the product of their number- and weight-average molar masses.

    Source:
      - Eqs. 39 and 59 in :cite:t:`macosko_new_1976`
      - Eqs. 1.26 and 1.29 in :cite:t:`miller_calculation_1979`

    :param a_species: The species with :math:`A` sites
    :param b_species: The species with :math:`B` sites
    :param p: The conversion of the :math:`A` sites, :math:`p_A \\in [0, \\min(1, 1/r)]`
    :return: The average molar masses, in the units of the molar masses of the species
    :raises ValueError: If the mixture has gelled. For the averages of its sol, pass the result of
        :func:`~pylimer_tools.calc.miller_macosko_generalizations.compute_sol_composition`
    """
    p, p_b = _validate_mixture(a_species, b_species, p)
    nr_of_bonds = p * _count_sites(a_species, "a_species")
    f_e = _average_over_sites(a_species, lambda s: s.functionality)
    g_e = _average_over_sites(b_species, lambda s: s.functionality)

    distance_to_gelation = 1 - p * p_b * (f_e - 1) * (g_e - 1)
    if distance_to_gelation <= 1e-12:
        raise ValueError(
            f"The weight-average molar mass is infinite at and beyond the gel point, got p = {p}. "
            "Use compute_sol_composition() for the averages of the sol."
        )

    # the averages of massless species need a unit, too, if the other masses have one
    unit_mass = next(
        (
            s.molar_mass
            for s in [*a_species, *b_species]
            if isinstance(s.molar_mass, pint.Quantity)
        ),
        1.0,
    )
    species = [*a_species, *b_species]
    mass = _compute_mass(species)
    m_a = 0.0 * unit_mass + _average_over_sites(a_species, lambda s: s.molar_mass)
    m_b = 0.0 * unit_mass + _average_over_sites(b_species, lambda s: s.molar_mass)
    unreacted = sum(
        s.amount
        * s.molar_mass
        * (
            s.molar_mass
            if s.weight_average_molar_mass is None
            else s.weight_average_molar_mass
        )
        for s in species
    )
    bonded = (
        nr_of_bonds
        * (p * (f_e - 1) * m_b * m_b + p_b * (g_e - 1) * m_a * m_a + 2 * m_a * m_b)
        / distance_to_gelation
    )
    return AverageMolarMasses(
        number_average=mass / (sum(s.amount for s in species) - nr_of_bonds),
        weight_average=(unreacted + bonded) / mass,
    )


def _validate_reactivity_ratio(reactivity_ratio: float) -> None:
    if not (reactivity_ratio >= 1 and math.isfinite(reactivity_ratio)):
        raise ValueError(
            f"reactivity_ratio must be >= 1 and finite, got {reactivity_ratio}."
        )


def _compute_end_conversions(
    time: float, reactivity_ratio: float
) -> tuple[float, float]:
    """Compute the conversions of the fast and slow ends; the time is in units of the rate of the slow ends."""
    return -math.expm1(-reactivity_ratio * time), -math.expm1(-time)


def _find_reaction_time(
    excess: Callable[[float, float], float], q_equal: float, reactivity_ratio: float
) -> float:
    """
    Find the time at which an increasing function of the conversions of both ends is zero.

    :param excess: The function of the conversions of the fast and the slow ends
    :param q_equal: The conversion in [0, 1) at which the function is zero for equal reactivity
    :param reactivity_ratio: The ratio of the rate constants
    """
    from scipy import optimize

    def excess_at(time: float) -> float:
        return excess(*_compute_end_conversions(time, reactivity_ratio))

    # at this time, both ends have reacted at least as far as with equal reactivity
    upper = -math.log1p(-q_equal)
    if excess_at(upper) <= 0:
        # rounding only: the ends are (almost) equally reactive
        return upper
    return float(optimize.brentq(excess_at, 0.0, upper, xtol=1e-15))


def compute_unequal_reactivity_probabilities(
    r: float, p: float, f: int, reactivity_ratio: float
) -> UnequalReactivityProbabilities:
    """
    Compute the conversions and Macosko and Miller's probabilities for :math:`A_f + B_2`,
    where one end of every strand reacts faster than the other one by the factor
    :math:`\\rho = k_1 / k_2`, e.g., since they are primary and secondary groups.

    The conversions follow from :math:`1 - q_1 = (1 - q_2)^{\\rho}` and :math:`q_1 + q_2 = 2 r p_A`.
    Then, :math:`\\alpha` is the one of equal reactivity with :math:`r p_A^2` replaced by :math:`q_1 q_2 / r`, and
    :math:`\\beta_i = 1 - q_i (1 - \\alpha^{f-1})`.

    The probability of a strand to be soluble is :math:`\\beta_1 \\beta_2`, to be dangling
    :math:`\\beta_1 (1 - \\beta_2) + \\beta_2 (1 - \\beta_1)`, and to be effective
    :math:`(1 - \\beta_1) (1 - \\beta_2)`, the square of which is the trapping factor.
    For crosslinkers, use :math:`\\alpha` as for equal reactivity.

    Source:
      - Eqs. 9, 11, 26 to 31 and A4 in :cite:t:`miller_average_1978` ("System 1", with :math:`a_f = 1`)

    :param r: The stoichiometric imbalance
    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`
    :param f: The functionality of the crosslinkers
    :param reactivity_ratio: The ratio :math:`\\rho \\geq 1` of the rate constants of the fast and the slow ends
    :return: The conversions of the two ends, and the probabilities to look out onto finite chains
    """
    _validate_reactivity_ratio(reactivity_ratio)
    p = _validate_r_and_p(r, p, f)
    f = int(f)

    sum_of_conversions = 2 * r * p
    if sum_of_conversions >= 2:
        q_fast = q_slow = 1.0
    elif sum_of_conversions <= 0:
        q_fast = q_slow = 0.0
    else:
        time = _find_reaction_time(
            lambda q_1, q_2: q_1 + q_2 - sum_of_conversions,
            sum_of_conversions / 2,
            reactivity_ratio,
        )
        q_fast, q_slow = _compute_end_conversions(time, reactivity_ratio)

    alpha = _solve_recursion(q_fast * q_slow / r, f) if r > 0 else 1.0
    p_infinite = 1 - alpha ** (f - 1)
    return UnequalReactivityProbabilities(
        q_fast=q_fast,
        q_slow=q_slow,
        p_f_a_out=alpha,
        p_f_b_out_fast=1 - q_fast * p_infinite,
        p_f_b_out_slow=1 - q_slow * p_infinite,
    )


def predict_gelation_point_with_unequal_reactivity(
    r: float, f: int, reactivity_ratio: float
) -> float:
    """
    Compute the critical crosslinker conversion for gelation of :math:`A_f + B_2`, where the ends of the
    strands are of unequal reactivity, i.e., the conversion at which :math:`q_1 q_2 (f - 1) = r`.

    Source:
      - Eq. 24 in :cite:t:`miller_average_1978` (with :math:`a_f = 1`)

    :param r: The stoichiometric imbalance
    :param f: The functionality of the crosslinkers
    :param reactivity_ratio: The ratio :math:`\\rho \\geq 1` of the rate constants of the fast and the slow ends
    :return: The conversion :math:`p_A` at gelation, or ``math.inf`` if gelation is impossible
    """
    _validate_reactivity_ratio(reactivity_ratio)
    if r <= 0 or f <= 2:
        return math.inf
    target = r / (f - 1)
    if math.isclose(target, 1.0, rel_tol=1e-12):
        p_gel = 1 / r
    elif target > 1:
        return math.inf
    else:
        time = _find_reaction_time(
            lambda q_1, q_2: q_1 * q_2 - target, math.sqrt(target), reactivity_ratio
        )
        p_gel = sum(_compute_end_conversions(time, reactivity_ratio)) / (2 * r)
    return _limit_gelation_point(p_gel, r)
