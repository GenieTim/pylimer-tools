"""
Utilities to cache, reduce and select data, and to handle physical units.

The names listed here are imported on first access, so that importing this package
does not load pandas or pint.
"""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from pylimer_tools.utils.cache_utility import (
        FileFingerprint,
        PathLike,
        do_cache,
        get_cache_file_name,
        get_file_fingerprint,
        load_cache,
    )
    from pylimer_tools.utils.data_utility import (
        apply_to_numeric_ignore_compat,
        get_tail,
        unify_data_stepsizes,
    )
    from pylimer_tools.utils.optimize_dataframe import reduce_mem_usage
    from pylimer_tools.utils.unit_utility import convert_to_registry, validate_quantity

__all__ = [
    "FileFingerprint",
    "PathLike",
    "apply_to_numeric_ignore_compat",
    "convert_to_registry",
    "do_cache",
    "get_cache_file_name",
    "get_file_fingerprint",
    "get_tail",
    "load_cache",
    "reduce_mem_usage",
    "unify_data_stepsizes",
    "validate_quantity",
]

_MODULE_PER_NAME: dict[str, str] = {
    "FileFingerprint": "cache_utility",
    "PathLike": "cache_utility",
    "do_cache": "cache_utility",
    "get_cache_file_name": "cache_utility",
    "get_file_fingerprint": "cache_utility",
    "load_cache": "cache_utility",
    "apply_to_numeric_ignore_compat": "data_utility",
    "get_tail": "data_utility",
    "unify_data_stepsizes": "data_utility",
    "reduce_mem_usage": "optimize_dataframe",
    "convert_to_registry": "unit_utility",
    "validate_quantity": "unit_utility",
}


def __getattr__(name: str) -> Any:
    if name not in _MODULE_PER_NAME:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    module = importlib.import_module(f"{__name__}.{_MODULE_PER_NAME[name]}")
    value = getattr(module, name)
    globals()[name] = value
    return value


def __dir__() -> list[str]:
    return sorted({*globals(), *__all__})
