"""
Helpers to validate :obj:`pint.Quantity` objects, and to combine quantities
which stem from different unit registries.
"""

from __future__ import annotations

from typing import Any, Optional

import pint


def convert_to_registry(
    quantity: pint.Quantity, ureg: pint.UnitRegistry
) -> pint.Quantity:
    """
    Express a quantity in another unit registry.

    pint refuses to combine quantities of different registries. This function rebuilds
    the quantity from its base units, such that it can be used with those of ``ureg``.

    :param quantity: The quantity to convert
    :param ureg: The unit registry the result shall belong to
    :return: The same physical quantity, belonging to ``ureg``. Unchanged if it already does.
    """
    if isinstance(quantity, ureg.Quantity):
        return quantity
    return ureg.Quantity.from_tuple(quantity.to_base_units().to_tuple())


def validate_quantity(
    quantity: Any,
    dimensionality: str,
    name: str,
    ureg: Optional[pint.UnitRegistry] = None,
) -> pint.Quantity:
    """
    Check that a value is a quantity with the expected dimensionality.

    :param quantity: The value to check
    :param dimensionality: The expected dimensionality, in pint's notation, e.g., ``"1/[volume]"``
    :param name: The name of the parameter, for the error message
    :param ureg: If given, the returned quantity belongs to this unit registry
    :return: The quantity
    :raises ValueError: If the value is not a quantity, or has another dimensionality
    """
    if not isinstance(quantity, pint.Quantity):
        raise ValueError("{} must be a pint.Quantity, got {!r}.".format(name, quantity))
    if not quantity.check(dimensionality):
        raise ValueError(
            "{} must have the dimensionality {}, got {} ({}).".format(
                name, dimensionality, quantity, quantity.dimensionality
            )
        )
    return quantity if ureg is None else convert_to_registry(quantity, ureg)
