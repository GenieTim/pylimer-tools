"""
This module provides access to various computations introduced in the Miller-Macosko theory.
See :cite:t:`miller_new_1976a` and :cite:t:`macosko_new_1976`.

Additional references used in the development of this module include
:cite:t:`langley_elastically_1968`, :cite:t:`miller_average_1978`,
:cite:t:`valles_properties_1979`, :cite:t:`miller_calculation_1979`,
:cite:t:`venkataraman_critical_1989`, :cite:t:`patel_elastic_1992`,
:cite:t:`aoyama_nonlinear_2021a`, :cite:t:`gusev_molecular_2022`,
and :cite:t:`tsimouri_comparison_2024`.

Caution:
      Not all systems are supported yet.
      In particular, for most methods, only A_f and B_2 is supported.
      Also, the systems are mostly assumed to be end-linked and monodisperse,
      and all reactive sites of a kind to be equally reactive.
      See :mod:`~pylimer_tools.calc.miller_macosko_generalizations` for mixtures of any functionalities,
      average molar masses before the gel point, the composition of the sol, and
      the unequal reactivity of :cite:t:`miller_average_1978`,
      and :ref:`miller_macosko_theory` for the equations of the original publications,
      including their misprints.

.. note::
    Throughout this module, the conversion ``p`` is the *crosslinker conversion*
    :math:`p_A \\in [0, \\min(1, 1/r)]`, i.e., the fraction of the crosslinkers' reactive
    sites that have reacted, as computed by
    :func:`~pylimer_tools.calc.structure_analysis.compute_crosslinker_conversion`.
    It is *not* the conversion of the minority species, :math:`p_{\\min} = \\max(1, r) \\, p_A`,
    as computed by :func:`~pylimer_tools.calc.structure_analysis.compute_extent_of_reaction`.
    The two only agree for :math:`r \\leq 1`.
    See :ref:`nomenclature_stoichiometry` for the definitions of
    :math:`r`, :math:`p_A`, :math:`p_{\\min}`, :math:`f` and :math:`b_2`.

"""

from __future__ import annotations

from collections import deque
import graphlib
import math
import warnings
from typing import Any, NamedTuple
from collections.abc import Callable

import pint

from pylimer_tools.calc.structure_analysis import (
    _resolve_chain_functionality_per_type,
    compute_crosslinker_conversion,
    count_strands_by_functionality,
    determine_chain_functionality_per_type,
)
from pylimer_tools.calc.stoichiometric_relationships import compute_number_fractions
from pylimer_tools.io.unit_styles import UnitStyle
from pylimer_tools.utils.unit_utility import validate_quantity
from pylimer_tools_cpp import Universe


class MillerMacoskoProbabilities(NamedTuple):
    """
    Probabilities that looking out from a reactive site leads to a finite chain.
    """

    #: :math:`\alpha = P(F_A^{out})`, looking out from a site of a crosslinker
    p_f_a_out: float
    #: :math:`\beta = P(F_B^{out})`, looking out from a site of a strand
    p_f_b_out: float


class ModulusDecomposition(NamedTuple):
    """
    Estimates of the plateau modulus, all in MPa.
    """

    #: The phantom contribution to the MMT modulus
    g_mmt_phantom: pint.Quantity
    #: The entanglement contribution to the MMT modulus
    g_mmt_entanglement: pint.Quantity
    #: The ideal affine network model (ANM) estimate, :math:`\nu_{B_2} k_B T`
    g_anm: pint.Quantity
    #: The ideal phantom network model (PNM) estimate, :math:`(1 - 2/f) \nu_{B_2} k_B T`
    g_pnm: pint.Quantity


def _sum_over_effective_crosslinks(
    f: int, alpha: float, weight: Callable[[int], float]
) -> float:
    """Compute sum_{m=3}^f weight(m) * P(X_{m,f}), i.e., over the elastically effective degrees m."""
    return sum(
        weight(m) * compute_probability_that_crosslink_is_effective(f, m, alpha)
        for m in range(3, f + 1)
    )


def _compute_effective_junction_factor(f: int, alpha: float) -> float:
    """Compute MMT junction prefactor sum_{m=3}^f ((m - 2) / 2) * P(X_{m,f})."""
    return _sum_over_effective_crosslinks(f, alpha, lambda m: (m - 2) / 2)


def _compute_thermal_energy(
    temperature: pint.Quantity | None, ureg: pint.UnitRegistry
) -> pint.Quantity:
    """Compute k_B * T, with a default temperature of 25 °C."""
    if temperature is None:
        temperature = 298.15 * ureg.kelvin
    temperature = validate_quantity(temperature, "[temperature]", "temperature", ureg)
    return (1 * ureg.boltzmann_constant * temperature.to("kelvin")).to("joule")


def _is_unreacted(network: Universe | None, p: float | None) -> bool:
    """Whether nothing has reacted according to the network, and no conversion says otherwise."""
    return network is not None and not p and network.get_nr_of_bonds() == 0


def predict_shear_modulus(
    network: Universe | None = None,
    *,
    g_e_1: pint.Quantity,
    ureg: pint.UnitRegistry | None = None,
    unit_style: None | UnitStyle = None,
    crosslinker_type: int | None = None,
    r: float | None = None,
    p: float | None = None,
    f: int | None = None,
    nu: pint.Quantity | None = None,
    temperature: pint.Quantity | None = None,
    functionality_per_type: dict | None = None,
    b2: float | None = None,
    w_bifunctional: float | None = None,
) -> pint.Quantity:
    """
    Predict the shear modulus using MMT Analysis.

    Source:
      - Eqs. 12, 18, 21 and 22 in :cite:t:`gusev_molecular_2022`
      - Eq. 1 in :cite:t:`tsimouri_comparison_2024`

    For the parameters, see :func:`~pylimer_tools.calc.miller_macosko_theory.compute_modulus_decomposition`.

    :param w_bifunctional: The weight fraction of the bifunctional strands among all strands, see
        :func:`~pylimer_tools.calc.miller_macosko_theory.compute_trapping_factor`. By default inferred from
        ``network``, or, if that is not specified, from ``b2`` for strands of equal molar mass.
    :return: G: The predicted shear modulus, in MPa

    ToDo:
      - Support more than one crosslinker type (as is supported by original formula)
    """
    decomposition = compute_modulus_decomposition(
        network=network,
        g_e_1=g_e_1,
        ureg=ureg,
        unit_style=unit_style,
        crosslinker_type=crosslinker_type,
        r=r,
        p=p,
        f=f,
        nu=nu,
        temperature=temperature,
        functionality_per_type=functionality_per_type,
        b2=b2,
        w_bifunctional=w_bifunctional,
    )
    return decomposition.g_mmt_phantom + decomposition.g_mmt_entanglement


def _predict_number_density(
    given_parameters: dict[str, Any], weight: Callable[[int], float]
) -> float | pint.Quantity:
    """Compute [A_f]_0 * sum_{m=3}^f weight(m) * P(X_{m,f}) for the number density predictors."""
    network: Universe | None = given_parameters["network"]
    concentration = given_parameters["crosslinker_number_density"]
    if network is None:
        if concentration is None:
            raise ValueError(
                "Either network or crosslinker_number_density must be specified."
            )
    else:
        crosslinker_type = given_parameters["crosslinker_type"]
        if concentration is None:
            concentration = (
                network.count_atom_types().get(crosslinker_type, 0)
                / network.get_volume()
            )
        if _is_unreacted(network, given_parameters["p"]):
            return 0.0 * concentration
    param = _compute_validate_parameters(given_parameters, ["f", "p_f_a_out"])
    return concentration * _sum_over_effective_crosslinks(
        int(param["f"]), param["p_f_a_out"], weight
    )


def predict_number_density_of_junction_points(
    network: Universe | None = None,
    crosslinker_type: int = 2,
    functionality_per_type: dict | None = None,
    r: float | None = None,
    p: float | None = None,
    b2: float | None = None,
    crosslinker_number_density: float | pint.Quantity | None = None,
) -> float | pint.Quantity:
    """
    Compute the number density of elastically effective junction points using MMT,
    :math:`\\mu = [A_f]_0 \\sum_{m=3}^{f} P(X_{m,f})`.

    Source:
      - Eq. 45 in :cite:t:`miller_new_1976a` (for :math:`P(X_{m,f})`)
      - Eq. 49 in :cite:t:`miller_new_1976a`, Eq. 20 in :cite:t:`tsimouri_comparison_2024`
      - :cite:t:`aoyama_nonlinear_2021a` (see supporting information for the formulae for f = 3 and f = 4)

    :param network: The network to compute the number density for
    :param crosslinker_type: The atom type to use to split the molecules
    :param functionality_per_type: a dictionary with key: type, and value: functionality of this atom type.
    :param r: The stoichiometric imbalance. Optional if network is specified
    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`. Optional if network is specified
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2. Defaults to 1.0 if ``network`` is not specified,
        otherwise inferred from ``network``.
    :param crosslinker_number_density: The initial number density of crosslinkers :math:`[A_f]_0`.
        If ``None``, the number of crosslinkers per volume of the ``network``.
    :return: mu: The predicted number density of junction points, in the units of ``crosslinker_number_density``
    """
    return _predict_number_density({**locals()}, lambda m: 1.0)


def predict_number_density_of_network_strands(
    network: Universe | None = None,
    crosslinker_type: int = 2,
    functionality_per_type: dict | None = None,
    r: float | None = None,
    p: float | None = None,
    b2: float | None = None,
    crosslinker_number_density: float | pint.Quantity | None = None,
) -> float | pint.Quantity:
    """
    Compute the number density of elastically effective network strands using MMT,
    :math:`\\nu = [A_f]_0 \\sum_{m=3}^{f} \\frac{m}{2} P(X_{m,f})`.

    Source:
      - Eq. 45 in :cite:t:`miller_new_1976a` (for :math:`P(X_{m,f})`)
      - Eq. 19 in :cite:t:`tsimouri_comparison_2024`
      - :cite:t:`aoyama_nonlinear_2021a` (see supporting information for the formulae for f = 3 and f = 4)

    .. note::
        Eq. 51 in :cite:t:`miller_new_1976a` weights with :math:`(m - 2)/2` instead, i.e., it is
        :math:`\\nu - \\mu`, the difference to
        :func:`~pylimer_tools.calc.miller_macosko_theory.predict_number_density_of_junction_points`.

    :param network: The network to compute the number density for
    :param crosslinker_type: The atom type to use to split the molecules
    :param functionality_per_type: a dictionary with key: type, and value: functionality of this atom type.
    :param r: The stoichiometric imbalance. Optional if network is specified
    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`. Optional if network is specified
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2. Defaults to 1.0 if ``network`` is not specified,
        otherwise inferred from ``network``.
    :param crosslinker_number_density: The initial number density of crosslinkers :math:`[A_f]_0`.
        If ``None``, the number of crosslinkers per volume of the ``network``.
    :return: nu: The predicted number density of network strands, in the units of ``crosslinker_number_density``
    """
    return _predict_number_density({**locals()}, lambda m: m / 2)


def compute_weight_fraction_of_dangling_chains(
    network: Universe | None = None,
    crosslinker_type: int = 2,
    functionality_per_type: dict | None = None,
    weight_fractions: dict | None = None,
    r: float | None = None,
    p: float | None = None,
    b2: float | None = None,
) -> float:
    """
    Compute the weight fraction of dangling (pendant) strands in infinite network

    Source:
      - Eq. 6.4 in :cite:t:`miller_calculation_1979`
      - Eq. 23 in :cite:t:`gusev_molecular_2022` (for the strands only)

    The mass of a crosslinker is assumed to be in its arms, :math:`M_A = M_{A_f} / f`.

    :param network: The network to compute the weight fraction for
    :param crosslinker_type: The atom type to use to split the molecules
    :param functionality_per_type: a dictionary with key: type, and value: functionality of this atom type.
    :param weight_fractions: a dictionary with the weight fraction of each type of atom
    :param r: The stoichiometric imbalance
    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2. Defaults to 1.0 if ``network`` is not specified,
        otherwise inferred from ``network``.
    :return: weightFraction :math:`\\Phi_d = w_p`: weightDangling/weightTotal
    """
    if _is_unreacted(network, p):
        return 0.0

    param = _compute_validate_parameters(
        {**locals()},
        ["functionality_per_type", "weight_fractions", "p_f_a_out", "p_f_b_out"],
    )

    functionality_per_type, weight_fractions, alpha, beta = (
        param["functionality_per_type"],
        param["weight_fractions"],
        param["p_f_a_out"],
        param["p_f_b_out"],
    )

    w_dangling = 0.0
    for atom_type, weight_fraction in weight_fractions.items():
        if atom_type == crosslinker_type:
            probabilities = compute_probability_that_crosslink_is_dangling(
                functionality_per_type[crosslinker_type], alpha
            )
            for i in range(functionality_per_type[crosslinker_type] - 1):
                probabilities += (
                    compute_probability_that_crosslink_with_degree_is_dangling(
                        functionality_of_monomer=functionality_per_type[
                            crosslinker_type
                        ],
                        degree_of_ineffectiveness=i,
                        p_f_a_out=alpha,
                    )
                    * (i / functionality_per_type[crosslinker_type])
                )
            w_dangling += probabilities * weight_fraction
        elif functionality_per_type[atom_type] == 2:
            w_dangling += (
                weight_fraction
                * compute_probability_that_bifunctional_monomer_is_dangling(beta)
            )
        elif functionality_per_type[atom_type] == 1:
            w_dangling += weight_fraction * (1.0 - beta)
        elif functionality_per_type[atom_type] == 0:
            # Solvent chains cannot be dangling
            w_dangling += 0.0
        else:
            raise NotImplementedError(
                "Currently, only monomeric, bifunctional, and junction "
                "functionalities are supported, "
                f"{functionality_per_type[atom_type]} given."
            )

    return w_dangling


def compute_weight_fraction_of_backbone(
    network: Universe | None = None,
    crosslinker_type: int = 2,
    functionality_per_type: dict | None = None,
    weight_fractions: dict | None = None,
    r: float | None = None,
    p: float | None = None,
    b2: float | None = None,
) -> float:
    """
    Compute the weight fraction of the backbone (elastically effective) strands in an infinite network

    Source:
      - Eq. 6.6 in :cite:t:`miller_calculation_1979`

    The mass of a crosslinker is assumed to be in its arms, :math:`M_A = M_{A_f} / f`.

    :param network: The polymer network to do the computation for
    :param crosslinker_type: The type of the junctions/crosslinkers to select them in the network
    :param functionality_per_type: a dictionary with key: atom type, and value: functionality atoms with this type.
    :param weight_fractions: a dictionary with the weight fraction of each type of atom
    :param r: The stoichiometric imbalance
    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2. Defaults to 1.0 if ``network`` is not specified,
        otherwise inferred from ``network``.
    :return: :math:`\\Phi_{el} = w_e`: weight fraction of network backbone
    """
    if _is_unreacted(network, p):
        return 0.0

    param = _compute_validate_parameters(
        {**locals()},
        ["functionality_per_type", "weight_fractions", "p_f_a_out", "p_f_b_out"],
    )

    functionality_per_type, weight_fractions, alpha, beta = (
        param["functionality_per_type"],
        param["weight_fractions"],
        param["p_f_a_out"],
        param["p_f_b_out"],
    )

    w_elastic = 0.0
    for atom_type, weight_fraction in weight_fractions.items():
        if atom_type == crosslinker_type:
            probabilities = 0.0
            for i in range(2, functionality_per_type[crosslinker_type] + 1):
                probabilities += compute_probability_that_crosslink_is_effective(
                    functionality_of_monomer=functionality_per_type[crosslinker_type],
                    expected_degree_of_effect=i,
                    p_f_a_out=alpha,
                ) * (i / functionality_per_type[crosslinker_type])
            w_elastic += probabilities * weight_fraction
        elif functionality_per_type[atom_type] == 2:
            w_elastic += (
                weight_fraction
                * compute_probability_that_bifunctional_monomer_is_effective(beta)
            )
        elif functionality_per_type[atom_type] <= 1:
            # Monofunctional chains and solvent cannot form elastically effective strands
            w_elastic += 0.0
        else:
            raise NotImplementedError(
                "Currently, only monomeric, bifunctional, and junction "
                "functionalities are supported, "
                f"{functionality_per_type[atom_type]} given."
            )

    return w_elastic


def compute_weight_fraction_of_soluble_material(
    network: Universe | None = None,
    crosslinker_type: int = 2,
    functionality_per_type: dict | None = None,
    weight_fractions: dict | None = None,
    r: float | None = None,
    p: float | None = None,
    b2: float | None = None,
) -> float:
    """
    Compute the weight fraction of soluble material by MMT.

    Source:
      - Eq. 39 in :cite:t:`miller_new_1976a`
      - Eq. A1 in :cite:t:`patel_elastic_1992` (with monofunctional chains)
      - :cite:t:`aoyama_nonlinear_2021a`

    :param network: The polymer network to do the computation for
    :param crosslinker_type: The type of the junctions/crosslinkers to select them in the network
    :param weight_fractions: a dictionary with key: type, and value: weight fraction of type.
            Pass if you want to omit the network.
    :param functionality_per_type: a dictionary with key: type, and value: functionality of this atom type.
          See: :meth:`~pylimer_tools_cpp.Universe.determine_functionality_per_type`.
    :param r: The stoichiometric imbalance
    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2. Defaults to 1.0 if ``network`` is not specified,
        otherwise inferred from ``network``.
    :return: :math:`W_{sol}` (float): The weight fraction of soluble material according to MMT.
    """
    if _is_unreacted(network, p):
        return 1.0

    param = _compute_validate_parameters(
        {**locals()},
        ["functionality_per_type", "weight_fractions", "p_f_a_out", "p_f_b_out"],
    )

    functionality_per_type, weight_fractions, alpha, beta = (
        param["functionality_per_type"],
        param["weight_fractions"],
        param["p_f_a_out"],
        param["p_f_b_out"],
    )

    w_sol = 0
    for key in weight_fractions:
        coefficient = alpha if key == crosslinker_type else beta
        if key not in weight_fractions or math.isclose(
            weight_fractions[key], 0.0, abs_tol=1e-10
        ):
            continue
        w_sol += weight_fractions[key] * (
            math.pow(coefficient, functionality_per_type[key])
        )

    return w_sol


def compute_weight_fraction_of_soluble_material_from_weight_fractions(
    r: float, p: float, f: int, w_f: float, w_g: float, g: int = 2
) -> float:
    """
    Use MMT to compute the weight fraction of soluble material using

    .. math::
        W_{sol} = w_{A_f} P(F_A^{out})^f + w_{B_g} [rpP(F_A^{out})^{f-1}+1-rp]^g

    :param r: The stoichiometric imbalance
    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`
    :param f: The functionality of the the crosslinker
    :param w_f: The weight fraction of the crosslinkers
    :param w_g: The weight fraction of ordinary chains
    :param g: The functionality of the ordinary chains. Only bifunctional chains are supported,
        since :math:`P(F_A^{out})` depends on it.
    :raises ValueError: If ``g`` is not 2
    """
    if g != 2:
        raise ValueError(f"Only chains of functionality g = 2 are supported, got {g}.")
    alpha, _ = compute_miller_macosko_probabilities(r, p, f)
    return w_f * (alpha**f) + w_g * ((r * p * (alpha ** (f - 1)) + 1 - r * p) ** g)


def _solve_recursion(k: float, f: int) -> float:
    """
    Compute the smallest root :math:`\\alpha` in [0, 1] of :math:`k \\alpha^{f-1} - \\alpha + 1 - k = 0`,
    see :func:`~pylimer_tools.calc.miller_macosko_theory.compute_miller_macosko_probabilities`.
    """
    if k * (f - 1) <= 1.0:
        return 1.0

    if k >= 1.0:
        alpha = 0.0
    elif f == 3:
        alpha = (1.0 - k) / k
    elif f == 4:
        alpha = math.sqrt(1.0 / k - 3.0 / 4.0) - 1.0 / 2.0
    else:
        try:
            from scipy import optimize
        except ImportError:
            raise ImportError(
                "scipy is required for crosslinker functionality > 4. "
                "Please install scipy or use f <= 4."
            )

        def deflated_polynomial(alpha_val: float) -> float:
            power_sum = 1.0
            for _ in range(f - 2):
                power_sum = power_sum * alpha_val + 1.0
            return k * power_sum - 1.0

        # The signs differ at the bounds: k - 1 < 0 and k * (f - 1) - 1 > 0
        alpha = float(
            optimize.brentq(deflated_polynomial, 0.0, 1.0, xtol=1e-15, maxiter=200)
        )
    # rounding only: the root is in [0, 1)
    return max(0.0, min(alpha, 1.0))


def compute_miller_macosko_probabilities(
    r: float, p: float, f: int, b2: float = 1.0
) -> MillerMacoskoProbabilities:
    """
    Compute Macosko and Miller's probabilities :math:`P(F_A)` and :math:`P(F_B)`
    i.e., the probability that a randomly chosen A (crosslink) or B (strand-end),
    respectively, is the start of a finite chain.

    With :math:`K = r p^2 b_2`, the recursion of the theory is
    :math:`K \\alpha^{f-1} - \\alpha + 1 - K = 0`. It always has the trivial root
    :math:`\\alpha = 1`. Dividing by :math:`(\\alpha - 1)` leaves

    .. math::
        K \\sum_{k=0}^{f-2} \\alpha^k = 1

    whose left-hand side increases strictly with :math:`\\alpha`. Thus, there is exactly
    one root in :math:`[0, 1)` beyond the gel point, i.e. for :math:`K (f - 1) > 1`, and none otherwise:
    then, all chains are finite, and both probabilities are 1.

    Sources:
        - Eqs. 11 to 16 in :cite:t:`miller_new_1976a`
        - :cite:t:`patel_elastic_1992` (with monofunctional chains, f = 4)
        - :cite:t:`urayama_damping_2004` (with monofunctional chains, f = 3)

    .. note::
        Currently, only systems with B_2, B_1 and A_f are supported.
        For other functionality distributions, see
        :func:`~pylimer_tools.calc.miller_macosko_generalizations.compute_mixture_probabilities`.

    :param r: The stoichiometric imbalance
    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`
    :param f: The functionality of the crosslinker
    :param b2: The fraction of reactive B sites belonging to bifunctional chains;
            defaults to 1.0 for no monofunctional chains (`0.0` for pure :math:`B_1`).
            Can be computed e.g. as :math:`b_2 = \\frac{2 \\cdot [B_2]}{[B_1] + 2 \\cdot [B_2]}`
    :return: The probabilities :math:`\\alpha = P(F_A)` and :math:`\\beta = P(F_B)`
    :raises ValueError: If a parameter is out of range
    """
    if not 0.0 <= b2 <= 1.0:
        raise ValueError(f"b2 must be in [0, 1], got b2 = {b2}")
    # Validate parameters and clamp tiny floating-point overshoot at p == p_max
    p = _validate_r_and_p(r, p, f)
    f = int(f)

    alpha = _solve_recursion(r * p * p * b2, f)
    p_b = min(1.0, r * p)
    beta = p_b * alpha ** (f - 1) + (1.0 - p_b)
    return MillerMacoskoProbabilities(alpha, min(beta, 1.0))


def compute_modulus_decomposition(
    network: Universe | None = None,
    *,
    g_e_1: pint.Quantity,
    ureg: pint.UnitRegistry | None = None,
    unit_style: None | UnitStyle = None,
    crosslinker_type: int | None = None,
    r: float | None = None,
    p: float | None = None,
    f: int | None = None,
    nu: pint.Quantity | None = None,
    temperature: pint.Quantity | None = None,
    functionality_per_type: dict | None = None,
    b2: float | None = None,
    w_bifunctional: float | None = None,
) -> ModulusDecomposition:
    """
    Compute four different estimates of the plateau modulus, using MMT, ANM and PNM.

    The quantities passed can belong to any unit registry.

    :param network: The polymer network to do the computation for
    :param g_e_1: The melt entanglement modulus :math:`G_e(1)` of the polymer, e.g., the parameter ``"Ge"`` of
        :func:`~pylimer_tools.io.bead_spring_parameter_provider.get_parameters_for_polymer`
    :param ureg: The unit registry the results shall belong to. Defaults to the one of ``unit_style``
    :param unit_style: The unit style of the network. Required if ``nu`` is to be computed from the network
    :param crosslinker_type: The type of the junctions/crosslinkers to select them in the network
    :param r: The stoichiometric imbalance. Optional if network is specified
    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`. Optional if network is specified
    :param f: The functionality of the the crosslinker. Optional if network is specified
    :param nu: The number density of reactive strands :math:`[B_2]_0 + [B_1]_0`, in 1/volume units.
        Optional if network is specified
    :param temperature: The temperature to compute the modulus at. Default: 298.15 K
    :param functionality_per_type: a dictionary with key: type, and value: functionality of this atom type.
        Optional, can be passed to improve performance
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2. Defaults to 1.0 if ``network`` is not specified,
        otherwise inferred from ``network``.
    :param w_bifunctional: The weight fraction of the bifunctional strands among all strands, see
        :func:`~pylimer_tools.calc.miller_macosko_theory.compute_trapping_factor`. By default inferred from
        ``network``, or, if that is not specified, from ``b2`` for strands of equal molar mass.
    :return: The four estimates, in MPa: The phantom
        (see also :func:`pylimer_tools.calc.miller_macosko_theory.compute_junction_modulus`)
        and the entanglement contribution to the MMT modulus, and the ideal ANM and PNM estimates.
        Only the bifunctional strands,
        :math:`\\nu_{B_2} = \\frac{b_2}{2 - b_2} \\nu`, count for the latter two, since
        monofunctional strands can never bear load.
    :raises ValueError: If a parameter is missing, out of range, or has the wrong dimensionality
    """
    if ureg is None:
        if unit_style is None:
            raise ValueError(
                "Unit style or unit registry must be specified to compute modulus."
            )
        ureg = unit_style.get_underlying_unit_registry()

    g_e_1 = validate_quantity(g_e_1, "[pressure]", "g_e_1", ureg)
    if nu is not None:
        nu = validate_quantity(nu, "1/[volume]", "nu", ureg)

    param = _compute_validate_parameters(
        {**locals()},
        ["f", "nu", "p_f_a_out", "p_f_b_out", "r", "b2", "w_bifunctional"],
    )
    f, r, b2 = int(param["f"]), param["r"], param["b2"]
    # computed from the network, nu belongs to the registry of the unit style
    nu = validate_quantity(param["nu"], "1/[volume]", "nu", ureg)

    nu_kbt = (nu * _compute_thermal_energy(temperature, ureg)).to("MPa")
    x_bifunctional, _ = compute_number_fractions(b2)
    g_anm = x_bifunctional * nu_kbt
    g_pnm = (1 - 2 / f) * g_anm
    # MMT:
    # Since nu = [B_2]_0 + [B_1]_0 and b2 = 2[B_2]_0 / (2[B_2]_0 + [B_1]_0),
    # total reactive B-site density is [B]_0 = 2 / (2 - b2) * nu,
    # hence [A_f]_0 = (r / f) * [B]_0 = (2 * r / (f * (2 - b2))) * nu.
    gamma_mmt = (2 * r / (f * (2 - b2))) * _compute_effective_junction_factor(
        f, param["p_f_a_out"]
    )
    return ModulusDecomposition(
        g_mmt_phantom=gamma_mmt * nu_kbt,
        g_mmt_entanglement=compute_entanglement_modulus(
            g_e_1, beta=param["p_f_b_out"], w_bifunctional=param["w_bifunctional"]
        ),
        g_anm=g_anm,
        g_pnm=g_pnm,
    )


def compute_extracted_modulus(
    p: float,
    r: float,
    f: int,
    g_e_1: pint.Quantity,
    w_sol: float,
    xlink_concentration_0: pint.Quantity,
    ureg: pint.UnitRegistry,
    temperature: pint.Quantity | None = None,
    b2: float = 1.0,
    w_bifunctional: float | None = None,
) -> pint.Quantity:
    """
    Compute MMT's modulus, assuming the soluble fraction is removed,

    .. math::
        G = (1 - W_{sol})^{-1/3} G_{junctions} + (1 - W_{sol})^{-2} T_e G_e(1)

    where all parameters refer to the network before the extraction.

    Source:
      - Eq. 3 in :cite:t:`tsimouri_comparison_2024`

    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`
    :param r: The stoichiometric imbalance
    :param f: The functionality of the crosslinkers
    :param g_e_1: The melt entanglement modulus :math:`G_e(1) = k_B T \\epsilon_e`
    :param w_sol: The soluble fraction (to be removed)
    :param xlink_concentration_0: [A_f]_0 before the extraction, in 1/volume units
    :param ureg: The unit registry to use
    :param temperature: The temperature; defaults to room temperature (25 °C)
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2
    :param w_bifunctional: The weight fraction of the bifunctional strands among all strands, see
        :func:`~pylimer_tools.calc.miller_macosko_theory.compute_trapping_factor`. By default inferred
        from ``b2`` for strands of equal molar mass.
    :return: The modulus of the extracted network, in MPa
    :raises ValueError: If a parameter is out of range, or has the wrong dimensionality
    """
    if not 0 <= w_sol < 1:
        raise ValueError(f"The soluble fraction w_sol must be in [0, 1), got {w_sol}.")

    junction_part = (1 - w_sol) ** (-1 / 3) * compute_junction_modulus(
        p=p,
        r=r,
        xlink_concentration_0=xlink_concentration_0,
        f=f,
        ureg=ureg,
        temperature=temperature,
        b2=b2,
    )
    entanglement_part = (1 - w_sol) ** (-2) * compute_entanglement_modulus(
        p=p,
        r=r,
        f=f,
        g_e_1=validate_quantity(g_e_1, "[pressure]", "g_e_1", ureg),
        b2=b2,
        w_bifunctional=w_bifunctional,
    )
    return junction_part + entanglement_part


def compute_entanglement_modulus(
    g_e_1: pint.Quantity,
    network: Universe | None = None,
    crosslinker_type: int = 2,
    p: float | None = None,
    r: float | None = None,
    f: int | None = None,
    b2: float | None = None,
    beta: float | None = None,
    w_bifunctional: float | None = None,
) -> pint.Quantity:
    """
    Compute MMT's entanglement contribution to the equilibrium shear modulus, given by
    :math:`k_B T \\epsilon_e T_e`.

    Source:
      - Eq. 52 in :cite:t:`miller_new_1976a`
      - Eq. 21 in :cite:t:`gusev_molecular_2022`

    :param g_e_1: The melt entanglement modulus :math:`G_e(1) = k_B T \\epsilon_e`
    :param network: The polymer network to do the computation for
    :param crosslinker_type: The type of the junctions/crosslinkers to select them in the network
    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`
    :param r: The stoichiometric imbalance
    :param f: The functionality of the crosslinkers
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2. Defaults to 1.0 if ``network`` is not specified,
        otherwise inferred from ``network``.
    :param beta: :math:`P(F_b^{out})`, optional
    :param w_bifunctional: The weight fraction of the bifunctional strands among all strands, see
        :func:`~pylimer_tools.calc.miller_macosko_theory.compute_trapping_factor`. By default inferred from
        ``network``, or, if that is not specified, from ``b2`` for strands of equal molar mass.
    :returns: :math:`T_e \\cdot G_e(1)`, in MPa
    """
    validate_quantity(g_e_1, "[pressure]", "g_e_1")
    param = _compute_validate_parameters(
        {**locals(), "p_f_b_out": beta},
        ["p_f_b_out", "w_bifunctional"],
    )

    return compute_trapping_factor(
        param["p_f_b_out"], param["w_bifunctional"]
    ) * g_e_1.to("MPa")


def compute_junction_modulus(
    p: float,
    r: float,
    xlink_concentration_0: pint.Quantity,
    ureg: pint.UnitRegistry,
    f: int,
    temperature: pint.Quantity | None = None,
    b2: float | None = None,
) -> pint.Quantity:
    """
    Compute MMT's junction modulus, given by
    :math:`G_{junctions} = k_B T [A_f]_0 \\sum_{m=3}^{f} \\frac{m-2}{2} P(X_{m,f})`.

    Source:
      - Eqs. 51 and 54 in :cite:t:`miller_new_1976a`
      - Eq. 18 in :cite:t:`gusev_molecular_2022`
      - Eq. 4 in :cite:t:`tsimouri_comparison_2024`

    :param p: The crosslinker conversion :math:`p_A \\in [0, \\min(1, 1/r)]`
    :param r: The stoichiometric imbalance
    :param xlink_concentration_0: [A_f]_0, in 1/volume units
    :param ureg: The unit registry to use
    :param f: The functionality of the crosslinkers
    :param temperature: The temperature; defaults to room temperature (25 °C)
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2. Defaults to 1.0
    :return: The junction modulus contribution, in MPa
    :raises ValueError: If a parameter is out of range, or has the wrong dimensionality
    """
    xlink_concentration_0 = validate_quantity(
        xlink_concentration_0, "1/[volume]", "xlink_concentration_0", ureg
    )
    if not xlink_concentration_0.magnitude >= 0:
        raise ValueError(
            f"xlink_concentration_0 must not be negative, got {xlink_concentration_0}."
        )
    param = _compute_validate_parameters(
        {**locals()},
        ["p_f_a_out"],
    )

    return (
        _compute_effective_junction_factor(int(f), param["p_f_a_out"])
        * xlink_concentration_0
        * _compute_thermal_energy(temperature, ureg)
    ).to("MPa")


def _validate_probability(value: float, name: str) -> None:
    if not 0 <= value <= 1:
        raise ValueError(f"{name} must be between 0 and 1, got {value}.")


def compute_trapping_factor(beta: float, w_bifunctional: float = 1.0) -> float:
    """
    Compute the Langley trapping factor :math:`T_e = p_{el}^2`, i.e., the probability that
    all four paths leading away from an entanglement of two strands lead to the infinite network,

    .. math::
        T_e = \\left[w_{B_2} (1 - P(F_B^{out}))^2\\right]^2

    Literature:
        - :cite:t:`langley_elastically_1968`
        - Eqs. 53 and 55 in :cite:t:`miller_new_1976a`
        - Eqs. 21 and 22 in :cite:t:`gusev_molecular_2022`

    Without monofunctional strands, :math:`1 - P(F_B^{out}) = (1 - P(F_A^{out})) / p_A` for any :math:`r`.
    The prefactor :math:`1 / (rp)` in Eq. 14 of :cite:t:`tsimouri_comparison_2024` is a misprint of :math:`1 / p`.

    :param beta: :math:`P(F_b^{out})`, see :func:`~pylimer_tools.calc.miller_macosko_theory.compute_miller_macosko_probabilities()`
    :param w_bifunctional: The weight fraction of the bifunctional strands :math:`w_{B_2}` among all strands, see
        :func:`~pylimer_tools.calc.stoichiometric_relationships.compute_weight_fractions`.
        Entanglements with monofunctional strands are never trapped. The default of 1.0 is
        only correct if there are none, since they cannot be inferred from ``beta``.
    :return: The Langley trapping factor
    """
    _validate_probability(beta, "beta")
    _validate_probability(w_bifunctional, "w_bifunctional")
    # for long strands reacting with small A_fs
    return (w_bifunctional * (1 - beta) ** 2) ** 2


def compute_probability_that_crosslink_is_effective(
    functionality_of_monomer: int, expected_degree_of_effect: int, p_f_a_out: float
) -> float:
    """
    Compute the probability that an Af, monomer will be an effective crosslink of exactly degree m

    :math:`P(X_m^f) = \\binom{f}{m} [P(F_A^{out})]^{f-m}[1-P(F_A^{out})]^m`

    Source:
        - Eq. 45 in :cite:t:`miller_new_1976a`

    :param functionality_of_monomer: f
    :param expected_degree_of_effect: m
    :param p_f_a_out: :math:`P(F_A^{out})`
    :return: The probability that a crosslink is effective
    """
    _validate_probability(p_f_a_out, "p_f_a_out")
    f = functionality_of_monomer
    m = expected_degree_of_effect
    if not 0 <= m <= f:
        raise ValueError(f"expected_degree_of_effect must be in [0, {f}], got {m}.")
    alpha = p_f_a_out
    return math.comb(f, m) * (alpha ** (f - m)) * ((1.0 - alpha) ** m)


def compute_probability_that_bifunctional_monomer_is_effective(
    p_f_b_out: float,
) -> float:
    """
    Consider a copolymerization of A_f with B_2.
    This function computes the probability that a random B_2 unit will be effective.

    :param p_f_b_out: :math:`P(F_B^{out})`
    :return: The probability that a bifunctional monomer is effective
    """
    _validate_probability(p_f_b_out, "p_f_b_out")
    return (1 - p_f_b_out) ** 2


def compute_probability_that_crosslink_with_degree_is_dangling(
    functionality_of_monomer: int, degree_of_ineffectiveness: int, p_f_a_out: float
) -> float:
    """
    Consider a copolymerization of A_f with B_2.
    This function computes the probability that a random A_f unit will have i pendant arms.

    Source:
        - Eq. 6.3 in :cite:t:`miller_calculation_1979`

    :param functionality_of_monomer: f
    :param degree_of_ineffectiveness: i
    :param p_f_a_out: :math:`P(F_A^{out})`
    :return: The probability that a crosslink with degree is dangling
    """
    _validate_probability(p_f_a_out, "p_f_a_out")
    f = functionality_of_monomer
    i = degree_of_ineffectiveness
    if not 0 <= i <= f - 2:
        raise ValueError(f"degree_of_ineffectiveness must be in [0, {f - 2}], got {i}.")
    alpha = p_f_a_out
    # The exponent f - 1 printed in Eq. 6.3 is a misprint: the probabilities would not add up to 1
    return math.comb(f, i) * (alpha ** (i)) * ((1.0 - alpha) ** (f - i))


def compute_probability_that_crosslink_is_dangling(
    functionality_of_monomer: int, p_f_a_out: float
) -> float:
    """
    Consider a copolymerization of A_f with B_2.
    This function computes the probability that a random A_f unit will be dangling (pendant).
    This is equal to the probability that only one of the arms is attached to the gel.

    Source:
        - Eq. 6.2 in :cite:t:`miller_calculation_1979`

    :param functionality_of_monomer: f
    :param p_f_a_out: :math:`P(F_A^{out})`
    :return: The probability that a crosslink is dangling
    """
    _validate_probability(p_f_a_out, "p_f_a_out")
    f = functionality_of_monomer
    alpha = p_f_a_out
    return math.comb(f, 1) * (alpha ** (f - 1)) * (1.0 - alpha)


def compute_probability_that_bifunctional_monomer_is_dangling(
    p_f_b_out: float,
) -> float:
    """
    Consider a copolymerization of A_f with B_2.
    This function computes the probability that a random B_2 unit will be dangling.

    Source:
        - Eq. 6.1 in :cite:t:`miller_calculation_1979`

    :param p_f_b_out: :math:`P(F_B^{out})`
    :return: The probability that a bifunctional monomer is dangling
    """
    _validate_probability(p_f_b_out, "p_f_b_out")
    return math.comb(2, 1) * (p_f_b_out) * (1.0 - p_f_b_out)


def _limit_gelation_point(p_gel: float, r: float) -> float:
    """Replace a gelation point by infinity if it is more than the maximum conversion, up to rounding."""
    p_max = predict_maximum_p(r=r, f=2)
    if math.isclose(p_gel, p_max, rel_tol=1e-12):
        return p_max
    return p_gel if p_gel < p_max else math.inf


def predict_gelation_point(r: float, f: int, b2: float = 1.0) -> float:
    """
    Compute the gelation point :math:`p_{gel}` as theoretically predicted
    (gelation point = critical crosslinker conversion for gelation)

    Source:
      - Eq. 41 in :cite:t:`macosko_new_1976` (with :math:`g_e - 1 = b_2`)
      - Eq. 27 in :cite:t:`miller_new_1976a`
      - :cite:t:`venkataraman_critical_1989`

    :param r: The stoichiometric imbalance of reactants (see: :func:`~pylimer_tools.calc.structure_analysis.compute_stoichiometric_imbalance`)
    :param f: functionality of the crosslinkers
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2
    :return: p_gel: The critical crosslinker conversion :math:`p_A` for gelation, or ``math.inf`` if gelation
        is impossible, i.e., if it would require more than the maximum conversion :math:`\\min(1, 1/r)`
    :raises ValueError: If ``b2`` is not in [0, 1]
    """
    _validate_probability(b2, "b2")
    if r <= 0 or f <= 1 or b2 == 0:
        return math.inf
    p_gel = math.sqrt(1 / (r * (f - 1) * b2))
    return _limit_gelation_point(p_gel, r)


def predict_maximum_p(r: float, f: int, b2: float = 1.0) -> float:
    """
    Compute the maximum crosslinker conversion :math:`p_A` possible given a stoichiometric imbalance,
    :math:`\\min(1, 1/r)`.

    :param r: The stoichiometric imbalance of reactants (see: :func:`~pylimer_tools.calc.structure_analysis.compute_stoichiometric_imbalance`)
    :param f: functionality of the crosslinkers
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2. Since `r` already includes the number of active sites, this argument
        is not necessary.
    :return: p_max: The maximum crosslinker conversion possible
    :raises ValueError: If ``r`` is negative or ``f`` is not positive
    """
    if not r >= 0:
        raise ValueError(
            f"The stoichiometric imbalance `r` must not be negative, got {r}"
        )
    if not f > 0:
        raise ValueError(f"The crosslinker functionality `f` must be positive, got {f}")
    return 1.0 if r <= 1 else 1.0 / r


def predict_p_from_w_sol(
    w_sol: float,
    network: Universe | None = None,
    crosslinker_type: int = 2,
    functionality_per_type: dict | None = None,
    weight_fractions: dict | None = None,
    r: float | None = None,
    b2: float | None = None,
) -> float:
    """
    Compute the crosslinker conversion :math:`p_A` based on the weight fraction of soluble material.

    :param w_sol: The weight fraction of soluble material
    :param network: The polymer network to do the computation for
    :param crosslinker_type: The type of the junctions/crosslinkers to select them in the network
    :param functionality_per_type: a dictionary with key: type, and value: functionality of this atom type
    :param weight_fractions: a dictionary with the weight fraction of each type of atom
    :param r: The stoichiometric imbalance
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites
        in a mixture of B1 and B2. Defaults to 1.0 if ``network`` is not specified,
        otherwise inferred from ``network``.
    :return: The crosslinker conversion :math:`p_A`
    :raises ValueError: If gelation is not possible, or no conversion leads to ``w_sol``. The latter happens
        for measurements below the soluble fraction at the maximum conversion;
        :cite:t:`tsimouri_comparison_2024` use the maximum conversion for these.
    """
    param = _compute_validate_parameters(
        {**locals()},
        ["functionality_per_type", "weight_fractions", "r", "b2"],
    )

    functionality_per_type, weight_fractions, r, b2 = (
        param["functionality_per_type"],
        param["weight_fractions"],
        param["r"],
        param["b2"],
    )

    f_crosslinker = functionality_per_type[crosslinker_type]
    p_gel = predict_gelation_point(r=r, f=f_crosslinker, b2=b2)
    p_max = predict_maximum_p(r=r, f=f_crosslinker, b2=b2)
    if math.isinf(p_gel):
        raise ValueError(
            f"Gelation is not possible for r = {r}, f = {f_crosslinker}, b2 = {b2} "
            f"(p_max = {p_max})."
        )

    def compute_wsol(p_val: float) -> float:
        return compute_weight_fraction_of_soluble_material(
            network=None,
            crosslinker_type=crosslinker_type,
            functionality_per_type=functionality_per_type,
            weight_fractions=weight_fractions,
            r=r,
            p=p_val,
            b2=b2,
        )

    w_gel = compute_wsol(p_gel)
    w_max = compute_wsol(p_max)
    if math.isclose(w_sol, w_gel, abs_tol=1e-12):
        return p_gel
    if math.isclose(w_sol, w_max, abs_tol=1e-12):
        return p_max
    if w_sol < w_max or w_sol > w_gel:
        raise ValueError(
            f"Target w_sol = {w_sol} is outside the achievable range [{w_max}, "
            f"{w_gel}] for p in [{p_gel}, {p_max}]."
        )

    try:
        from scipy import optimize
    except ImportError:
        raise ImportError(
            "scipy is required for predicting p from w_sol. "
            "Please install scipy to use this functionality."
        )

    res = optimize.root_scalar(
        lambda p_val: compute_wsol(p_val) - w_sol,
        bracket=(p_gel, p_max),
        method="brentq",
    )
    if not res.converged:
        warnings.warn("The p predicted from w_sol might be incorrect")
    return float(res.root)


def _validate_r_and_p(r: float, p: float, f: int) -> float:
    """
    Validate the parameters used in Miller-Macosko theory calculations.

    This function checks if the stoichiometric imbalance, crosslinker conversion,
    and crosslinker functionality are within valid ranges. It also verifies that
    the crosslinker conversion does not exceed the maximum possible value given
    the stoichiometric imbalance and functionality (allowing 1e-12 floating-point
    rounding tolerance and returning the clamped value).

    :param r: The stoichiometric imbalance (ratio of reactive groups)
    :param p: The crosslinker conversion :math:`p_A`
    :param f: The functionality of the crosslinker (number of reactive groups)
    :return: Validated (and tolerance-clamped) conversion ``p``
    :raises ValueError: If any parameter is outside its valid range or if p exceeds
                       the maximum possible conversion
    """
    if not (p >= 0 and math.isfinite(p)):
        raise ValueError(
            f"The crosslinker conversion `p` must be >= 0 and finite, got {p}"
        )
    if not (r >= 0 and math.isfinite(r)):
        raise ValueError(
            f"The stoichiometric imbalance `r` must be >= 0 and finite, got {r}"
        )
    if f < 2 or f != int(f):
        raise ValueError(
            f"The crosslinker functionality `f` must be an integer >= 2, got {f}"
        )
    p_max = predict_maximum_p(r=r, f=f)
    if p > p_max:
        if math.isclose(p, p_max, rel_tol=1e-12, abs_tol=1e-12):
            return p_max
        raise ValueError(
            f"For a system with r = {r} and f = {f}, p (in terms of crosslinkers) "
            f"must be <= {p_max}, {p} given."
        )
    return p


class _ParamValidatorAssembler:
    """
    A class to compute and validate one parameter.
    """

    def __init__(
        self,
        param_name: str,
        param_func: Callable[[dict[str, Any]], Any] | None,
        param_validator: Callable[[Any], bool],
        dependencies: list[str],
        default_func: Callable[[dict[str, Any]], Any] | None = None,
    ):
        self.param_name = param_name
        self.param_func = param_func
        self.param_validator = param_validator
        self.dependencies = dependencies
        self.default_func = default_func


"""
A list of parameter validators and assemblers used to compute and validate
parameters for Miller-Macosko theory calculations.

Each validator assembler contains:
- param_name: The name of the parameter to validate
- param_func: A function that computes the parameter value from other parameters
- param_validator: A function that validates the parameter value
- dependencies: A list of parameter names that the parameter depends on
- default_func: Optional; a function that provides the value if there is no network to compute it from

This list is used by the _compute_validate_parameters function to automatically
compute missing parameters and validate existing ones
when performing Miller-Macosko theory calculations.
"""


def _infer_crosslinker_type(p: dict[str, Any]) -> int:
    """Infer crosslinker atom type from explicit functionality_per_type or network."""
    func_per_type = p.get("functionality_per_type")
    if isinstance(func_per_type, dict) and func_per_type:
        non_none = {k: v for k, v in func_per_type.items() if v is not None}
        if non_none:
            return max(non_none, key=lambda k: non_none[k])
    bead_func = p["network"].determine_functionality_per_type()
    if not bead_func:
        raise ValueError("Cannot determine crosslinker_type for an empty network.")
    return max(bead_func, key=lambda k: bead_func[k])


def _get_cached_strand_counts(p: dict[str, Any]) -> dict[int, int]:
    """Compute and cache strand functionality counts once per MMT evaluation."""
    cached = p.get("_strand_counts")
    if isinstance(cached, dict):
        return cached
    counts = count_strands_by_functionality(
        network=p["network"],
        crosslinker_type=p["crosslinker_type"],
        functionality_per_type=p["functionality_per_type"],
    )
    p["_strand_counts"] = counts
    return counts


def _compute_functionality_per_type(p: dict[str, Any]) -> dict[int, int]:
    """Infer complete functionality_per_type map from network and optional f."""
    inferred = determine_chain_functionality_per_type(
        p["network"], crosslinker_type=p["crosslinker_type"]
    )
    if p.get("f") is not None:
        inferred[p["crosslinker_type"]] = int(p["f"])
    return inferred


def _compute_r_from_cached(p: dict[str, Any]) -> float:
    """Compute stoichiometric imbalance sharing cached strand counts."""
    network: Universe = p["network"]
    if network.get_nr_of_atoms() == 0:
        return 0.0
    crosslinker_type: int = p["crosslinker_type"]
    atom_counts = network.count_atom_types()
    if crosslinker_type not in atom_counts:
        return 0.0
    strand_counts = _get_cached_strand_counts(p)
    other_formable = sum(func * cnt for func, cnt in strand_counts.items() if func > 0)
    if other_formable == 0:
        return math.inf
    crosslinker_formable = (
        atom_counts[crosslinker_type] * p["functionality_per_type"][crosslinker_type]
    )
    return crosslinker_formable / other_formable


def _compute_b2_from_cached(p: dict[str, Any]) -> float:
    """Compute b2 sharing cached strand counts."""
    if p["network"].get_nr_of_atoms() == 0:
        return 1.0
    strand_counts = _get_cached_strand_counts(p)
    n_mono = strand_counts.get(1, 0)
    n_bi = strand_counts.get(2, 0)
    total_sites = n_mono + 2 * n_bi
    if total_sites == 0:
        return 1.0
    return (2 * n_bi) / total_sites


def _get_default_b2(given_parameters: dict[str, Any]) -> float:
    """
    The b2 to use if there is no network to infer it from.

    :raises ValueError: If there are monofunctional strands, for which there is no sensible default
    """
    functionalities = given_parameters.get("functionality_per_type") or {}
    weight_fractions = given_parameters.get("weight_fractions") or {}
    if any(
        functionality == 1 and weight_fractions.get(atom_type, 1.0) > 0
        for atom_type, functionality in functionalities.items()
    ):
        raise ValueError(
            "b2 must be specified if there are monofunctional strands but no network."
        )
    return 1.0


def _compute_w_bifunctional(p: dict[str, Any]) -> float:
    """Compute the weight fraction of the bifunctional strands among all strands, including solvent."""
    strand_weights = {
        atom_type: weight
        for atom_type, weight in p["weight_fractions"].items()
        if atom_type != p["crosslinker_type"]
    }
    total = sum(strand_weights.values())
    if total == 0:
        return 1.0
    return (
        sum(
            weight
            for atom_type, weight in strand_weights.items()
            if p["functionality_per_type"][atom_type] == 2
        )
        / total
    )


def _get_default_w_bifunctional(given_parameters: dict[str, Any]) -> float:
    """The weight fraction of the bifunctional strands if all strands have the same molar mass."""
    b2 = given_parameters.get("b2")
    if b2 is None:
        b2 = _get_default_b2(given_parameters)
    return compute_number_fractions(b2).bifunctional


def _compute_reactive_strand_number_density(p: dict[str, Any]) -> pint.Quantity:
    """Compute reactive strand number density ([B_2]_0 + [B_1]_0) / V, excluding solvent (B_0)."""
    network: Universe = p["network"]
    strand_counts = _get_cached_strand_counts(p)
    n_reactive_strands = sum(cnt for func, cnt in strand_counts.items() if func > 0)
    return n_reactive_strands / (
        network.get_volume() * p["unit_style"].get_base_unit_of("volume")
    )


_validators_assembler = [
    _ParamValidatorAssembler(
        "functionality_per_type",
        _compute_functionality_per_type,
        lambda x: isinstance(x, dict),
        ["network", "crosslinker_type"],
    ),
    _ParamValidatorAssembler(
        "weight_fractions",
        lambda p: p["network"].compute_weight_fractions(),
        lambda x: isinstance(x, dict),
        ["network"],
    ),
    _ParamValidatorAssembler(
        "crosslinker_type",
        _infer_crosslinker_type,
        lambda x: isinstance(x, int) and x >= 0,
        ["network"],
    ),
    _ParamValidatorAssembler(
        "f",
        lambda p: p["functionality_per_type"].get(p["crosslinker_type"], 0),
        lambda f: f >= 2 and math.isfinite(f),
        ["functionality_per_type", "crosslinker_type"],
    ),
    _ParamValidatorAssembler(
        "r",
        _compute_r_from_cached,
        lambda r: r >= 0 and math.isfinite(r),
        ["network", "crosslinker_type", "functionality_per_type"],
    ),
    _ParamValidatorAssembler(
        "p",
        lambda p: compute_crosslinker_conversion(
            network=p["network"],
            crosslinker_type=p["crosslinker_type"],
            f=p.get("f"),
            functionality_per_type=p["functionality_per_type"],
        ),
        lambda p: 0 <= p <= 1,
        ["network", "crosslinker_type", "functionality_per_type"],
    ),
    _ParamValidatorAssembler(
        "nu",
        _compute_reactive_strand_number_density,
        lambda nu: nu.magnitude > 0 and math.isfinite(nu.magnitude),
        ["network", "crosslinker_type", "unit_style", "functionality_per_type"],
    ),
    _ParamValidatorAssembler(
        "b2",
        _compute_b2_from_cached,
        lambda b2: 0 <= b2 <= 1,
        ["network", "crosslinker_type", "functionality_per_type"],
        default_func=_get_default_b2,
    ),
    _ParamValidatorAssembler(
        "w_bifunctional",
        _compute_w_bifunctional,
        lambda w: 0 <= w <= 1,
        ["network", "crosslinker_type", "functionality_per_type", "weight_fractions"],
        default_func=_get_default_w_bifunctional,
    ),
    _ParamValidatorAssembler(
        "p_f_a_out",
        lambda p: compute_miller_macosko_probabilities(
            r=p["r"], p=p["p"], f=p["f"], b2=p["b2"]
        )[0],
        lambda alpha: 0 <= alpha <= 1,
        ["r", "p", "f", "b2"],
    ),
    _ParamValidatorAssembler(
        "p_f_b_out",
        lambda p: compute_miller_macosko_probabilities(
            r=p["r"], p=p["p"], f=p["f"], b2=p["b2"]
        )[1],
        lambda beta: 0 <= beta <= 1,
        ["r", "p", "f", "b2"],
    ),
    _ParamValidatorAssembler(
        "network",
        None,
        lambda x: isinstance(x, Universe),
        [],
    ),
    _ParamValidatorAssembler(
        "unit_style",
        None,
        lambda x: isinstance(x, UnitStyle),
        [],
    ),
]
_validator_per_name = {v.param_name: v for v in _validators_assembler}


def _compute_validate_parameters(
    given_parameters: dict[str, Any], required_parameters: list[str]
) -> dict[str, Any]:
    """
    Compute missing parameters (e.g. from ``network``) and validate parameters.
    """
    given_parameters = dict(given_parameters)

    def _param_is_ready(param: str) -> bool:
        return param in given_parameters and given_parameters[param] is not None

    def _validate(param_name: str) -> None:
        if not _validator_per_name[param_name].param_validator(
            given_parameters[param_name]
        ):
            raise ValueError(
                f"Invalid value for parameter '{param_name}' (got "
                f"{given_parameters[param_name]})."
            )

    p_given = given_parameters.get("p")
    if p_given is not None and math.isclose(p_given, 1.0, rel_tol=1e-12):
        # rounding only
        given_parameters["p"] = min(p_given, 1.0)

    # first, validate existing required parameters
    present = [d for d in required_parameters if _param_is_ready(d)]
    for p in present:
        _validate(p)

    # If crosslinker_type is missing, infer it from explicit functionality_per_type or network
    if not _param_is_ready("crosslinker_type"):
        if (
            _param_is_ready("functionality_per_type")
            and given_parameters["functionality_per_type"]
        ):
            given_parameters["crosslinker_type"] = _infer_crosslinker_type(
                given_parameters
            )
            _validate("crosslinker_type")
        elif _param_is_ready("network"):
            _validate("network")
            if given_parameters["network"].get_nr_of_atoms() > 0:
                given_parameters["crosslinker_type"] = _infer_crosslinker_type(
                    given_parameters
                )
                _validate("crosslinker_type")

    # If network and a (possibly partial) functionality_per_type were both provided,
    # complete missing atom types using chain functionality inference.
    if (
        _param_is_ready("network")
        and _param_is_ready("crosslinker_type")
        and _param_is_ready("functionality_per_type")
    ):
        _validate("network")
        _validate("crosslinker_type")
        _validate("functionality_per_type")
        resolved_func = _resolve_chain_functionality_per_type(
            given_parameters["network"],
            given_parameters["crosslinker_type"],
            given_parameters["functionality_per_type"],
        )
        if (
            _param_is_ready("f")
            and given_parameters["crosslinker_type"]
            not in given_parameters["functionality_per_type"]
        ):
            _validate("f")
            resolved_func[given_parameters["crosslinker_type"]] = int(
                given_parameters["f"]
            )
        given_parameters["functionality_per_type"] = resolved_func

    # Backwards BFS from missing required parameters, stopping at ready parameters
    ts: graphlib.TopologicalSorter[str] = graphlib.TopologicalSorter()
    missing_inputs: list[str] = []
    visited: set[str] = set()
    validated_ready: set[str] = set(present)
    queue: deque[str] = deque(
        param for param in required_parameters if not _param_is_ready(param)
    )

    while queue:
        param = queue.popleft()
        if param in visited:
            continue
        visited.add(param)
        spec = _validator_per_name.get(param)
        if spec is None or spec.param_func is None:
            missing_inputs.append(param)
            continue
        if spec.default_func is not None and not _param_is_ready("network"):
            given_parameters[param] = spec.default_func(given_parameters)
            continue
        ts.add(param, *(d for d in spec.dependencies if not _param_is_ready(d)))
        for dep in spec.dependencies:
            if not _param_is_ready(dep):
                if dep not in visited:
                    queue.append(dep)
            elif dep in _validator_per_name and dep not in validated_ready:
                _validate(dep)
                validated_ready.add(dep)

    if missing_inputs:
        raise ValueError(
            "Missing required parameters: {}.".format(", ".join(missing_inputs))
        )

    for param in ts.static_order():
        if _param_is_ready(param):
            continue
        if param in ("p_f_a_out", "p_f_b_out"):
            alpha, beta = compute_miller_macosko_probabilities(
                r=given_parameters["r"],
                p=given_parameters["p"],
                f=given_parameters["f"],
                b2=given_parameters["b2"],
            )
            if not _param_is_ready("p_f_a_out"):
                given_parameters["p_f_a_out"] = alpha
                _validate("p_f_a_out")
            if not _param_is_ready("p_f_b_out"):
                given_parameters["p_f_b_out"] = beta
                _validate("p_f_b_out")
        else:
            param_func = _validator_per_name[param].param_func
            assert param_func is not None
            given_parameters[param] = param_func(given_parameters)
            _validate(param)

    return given_parameters
