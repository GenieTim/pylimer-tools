"""
Module for calculating stoichiometric relationships in polymer networks.

In particular, it helps to work with the parameter `b2`, which is the mole fraction
of reactive sites in B2 among all reactive sites in a mixture of B1 and B2.
"""

import math
from typing import NamedTuple, Union, cast

import pint

from pylimer_tools.utils.unit_utility import validate_quantity


class StrandFractions(NamedTuple):
    """
    Fractions of the bifunctional and monofunctional strands. They add up to one.
    """

    #: Fraction of the bifunctional (:math:`B_2`) strands
    bifunctional: float
    #: Fraction of the monofunctional (:math:`B_1`) strands
    monofunctional: float


def _validate_b2(b2: float) -> None:
    if not 0.0 <= b2 <= 1.0:
        raise ValueError("b2 must be between 0 and 1, got {}.".format(b2))


def _validate_molecular_weight(mw: pint.Quantity, name: str) -> pint.Quantity:
    validate_quantity(mw, "[mass]/[substance]", name)
    if not (mw.magnitude > 0 and math.isfinite(mw.magnitude)):
        raise ValueError("{} must be positive and finite, got {}.".format(name, mw))
    return mw


def _are_monofunctional_strands_absent(
    mw_monofunctional: Union[pint.Quantity, None], b2: float
) -> bool:
    """
    Whether no molecular weight is given for monofunctional strands.

    :raises ValueError: If it is not given even though `b2` implies such strands
    """
    if mw_monofunctional is not None and (
        math.isfinite(mw_monofunctional.magnitude) and mw_monofunctional.magnitude != 0
    ):
        return False
    if b2 != 1.0:
        raise ValueError(
            "If no monofunctional strands are present, b2 must be 1.0, got {}.".format(
                b2
            )
        )
    return True


def compute_number_fractions(
    b2: float = 1.0,
) -> StrandFractions:
    """
    Compute the number fractions of bifunctional and monofunctional strands.

    From :math:`b_2 = 2 n_{B_2} / (n_{B_1} + 2 n_{B_2})` follows
    :math:`x_{B_2} = n_{B_2} / (n_{B_1} + n_{B_2}) = b_2 / (2 - b_2)`.

    :param b2: The mole fraction of reactive sites in B2 among all reactive sites in a mixture of B1 and B2
    :return: The number fractions (x_bifunctional, x_monofunctional)
    :raises ValueError: If b2 is not in [0, 1]
    """
    _validate_b2(b2)
    return StrandFractions(
        bifunctional=b2 / (2.0 - b2), monofunctional=2.0 * (1.0 - b2) / (2.0 - b2)
    )


def compute_strand_number_density(
    mw_bifunctional: pint.Quantity,
    density: pint.Quantity,
    mw_monofunctional: Union[pint.Quantity, None] = None,
    b2: float = 1.0,
) -> pint.Quantity:
    """
    Compute the number of strands per volume of the polymer network,

    .. math::
        \\nu = \\frac{\\rho N_A}{\\langle M \\rangle_n}
        = \\frac{\\rho N_A}{x_{B_2} M_{B_2} + x_{B_1} M_{B_1}}

    with the number fractions :math:`x` of the strands. The mass of the crosslinkers is neglected.

    :param mw_bifunctional: The molecular weight of the bifunctional strands, in [mass]/[substance]
    :param density: The mass density of the polymer network
    :param mw_monofunctional: The molecular weight of the monofunctional strands. None if not present
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites in a mixture of B1 and B2
    :return: The number density of all strands (:math:`B_2` and :math:`B_1`), in 1/nm^3
    :raises ValueError: If a parameter is out of range or has the wrong dimensionality
    """
    _validate_b2(b2)
    _validate_molecular_weight(mw_bifunctional, "mw_bifunctional")
    ureg = mw_bifunctional._REGISTRY
    density = validate_quantity(density, "[mass]/[volume]", "density", ureg)

    mean_mw = mw_bifunctional
    if not _are_monofunctional_strands_absent(mw_monofunctional, b2):
        mw_monofunctional = validate_quantity(
            _validate_molecular_weight(
                cast(pint.Quantity, mw_monofunctional), "mw_monofunctional"
            ),
            "[mass]/[substance]",
            "mw_monofunctional",
            ureg,
        )
        x_bifunctional, x_monofunctional = compute_number_fractions(b2)
        mean_mw = (
            x_bifunctional * mw_bifunctional + x_monofunctional * mw_monofunctional
        )

    return cast(
        pint.Quantity,
        (density / mean_mw * (1 * ureg.avogadro_constant)).to("1/nanometer**3"),
    )


def compute_weight_fractions(
    mw_bifunctional: pint.Quantity,
    mw_monofunctional: Union[pint.Quantity, None] = None,
    b2: float = 1.0,
) -> StrandFractions:
    """
    Compute the weight fractions of bifunctional and monofunctional strands.

    :param mw_bifunctional: The molecular weight of the bifunctional strands, in [mass]/[substance]
    :param mw_monofunctional: The molecular weight of the monofunctional strands. None if not present
    :param b2: The mole fraction of reactive sites in B2 among all reactive sites in a mixture of B1 and B2
    :return: The weight fractions (w_bifunctional, w_monofunctional)
    :raises ValueError: If a parameter is out of range or has the wrong dimensionality
    """
    _validate_b2(b2)
    _validate_molecular_weight(mw_bifunctional, "mw_bifunctional")
    if _are_monofunctional_strands_absent(mw_monofunctional, b2):
        return StrandFractions(bifunctional=1.0, monofunctional=0.0)
    _validate_molecular_weight(
        cast(pint.Quantity, mw_monofunctional), "mw_monofunctional"
    )

    x_bifunctional, x_monofunctional = compute_number_fractions(b2)
    mass_bifunctional = x_bifunctional * mw_bifunctional.to("g/mol").magnitude
    mass_monofunctional = (
        x_monofunctional * cast(pint.Quantity, mw_monofunctional).to("g/mol").magnitude
    )
    total_mass = mass_bifunctional + mass_monofunctional
    return StrandFractions(
        bifunctional=mass_bifunctional / total_mass,
        monofunctional=mass_monofunctional / total_mass,
    )
