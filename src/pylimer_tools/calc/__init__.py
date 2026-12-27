"""
Theoretical predictions and structure analysis for polymer networks.

- :mod:`~pylimer_tools.calc.miller_macosko_theory`: predictions from Miller–Macosko theory
- :mod:`~pylimer_tools.calc.miller_macosko_generalizations`: its extensions to mixtures, molar masses, and unequal reactivity
- :mod:`~pylimer_tools.calc.stoichiometric_relationships`: conversions between mixture compositions
- :mod:`~pylimer_tools.calc.structure_analysis`: measurements on a :class:`~pylimer_tools_cpp.Universe`
"""

from . import (
    miller_macosko_generalizations,
    miller_macosko_theory,
    stoichiometric_relationships,
    structure_analysis,
)

__all__ = [
    "miller_macosko_generalizations",
    "miller_macosko_theory",
    "stoichiometric_relationships",
    "structure_analysis",
]
