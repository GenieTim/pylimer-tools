"""
Utility functions to reduce the memory usage of a pandas DataFrame.
Particularly useful when dealing with large datasets, e.g. output from long LAMMPS simulation runs.

Heavily inspired by the following sources:
- https://medium.com/bigdatarepublic/advanced-pandas-optimize-speed-and-memory-a654b53be6c2
- https://stackoverflow.com/questions/57531388/how-can-i-reduce-the-memory-of-a-pandas-dataframe
"""

from __future__ import annotations

from typing import Any
from collections.abc import Sequence

import numpy as np
import pandas as pd

_SIGNED_DTYPES: tuple[type[np.integer[Any]], ...] = (
    np.int8,
    np.int16,
    np.int32,
    np.int64,
)
_UNSIGNED_DTYPES: tuple[type[np.integer[Any]], ...] = (
    np.uint8,
    np.uint16,
    np.uint32,
    np.uint64,
)


def _downcast_integers(series: pd.Series, allow_unsigned: bool) -> pd.Series:
    """
    Convert to the smallest integer type that holds all values.
    """
    c_min, c_max = int(series.min()), int(series.max())
    candidates = _SIGNED_DTYPES
    if series.dtype.kind == "u" or (allow_unsigned and c_min >= 0):
        candidates = _UNSIGNED_DTYPES
    for dtype in candidates:
        info = np.iinfo(dtype)
        if info.min <= c_min and c_max <= info.max:
            return series.astype(dtype)
    return series


def _downcast_floats(series: pd.Series) -> pd.Series:
    """
    Convert to float32, unless this loses more than the digits beyond its precision.
    """
    values = series.to_numpy()
    finite = values[np.isfinite(values)]
    magnitudes = np.abs(finite[finite != 0])
    if magnitudes.size > 0:
        info = np.finfo(np.float32)
        if magnitudes.max() > info.max or magnitudes.min() < info.tiny:
            return series
        # distinct whole numbers, e.g. time steps, would coincide after rounding
        if np.all(finite == np.trunc(finite)) and np.any(
            finite.astype(np.float32).astype(np.float64) != finite
        ):
            return series
    return series.astype(np.float32)


def _convert_to_category(series: pd.Series) -> pd.Series:
    """
    Convert to a category, if this saves memory and keeps all values.
    """
    try:
        nr_of_unique_values = series.nunique(dropna=False)
    except TypeError:  # not hashable
        return series
    if nr_of_unique_values >= 0.5 * len(series):
        return series
    # Values of different types can be equal (1 == 1.0 == True), and would be merged.
    # infer_dtype is faster than checking the types, but lumps, e.g., int and np.int64
    # together, or all types it does not know: it is only conclusive for strings.
    if (
        pd.api.types.infer_dtype(series, skipna=True) != "string"
        and len({type(value) for value in series.dropna()}) > 1
    ):
        return series
    return series.astype("category")


def reduce_mem_usage(
    df: pd.DataFrame,
    *,
    subset: Sequence[str] | None = None,
    inplace: bool = False,
    allow_float32: bool = False,
    allow_unsigned: bool = False,
    obj_to_category: bool = False,
    datetime_features: Sequence[str] | None = None,
    print_stats: bool = False,
) -> pd.DataFrame:
    """
    Convert the columns of a dataframe to data types which need less memory.

    By default, all values are preserved exactly: only integers are converted, to the
    smallest type of the same signedness that can hold them.
    Pandas' nullable extension types are not changed.

    :param df: dataframe to reduce
    :type df: pd.DataFrame
    :param subset: subset of columns to convert; all columns if None
    :type subset: Optional[Sequence[str]]
    :param inplace: whether to modify the dataframe in place, instead of a copy
    :type inplace: bool
    :param allow_float32: whether to convert float64 to float32, i.e., to round to about 7 digits.
        Columns that would overflow or underflow, and whole numbers that would
        be changed (such as large time steps), are kept as float64.
    :type allow_float32: bool
    :param allow_unsigned: whether to convert signed integers to unsigned ones if none is negative.
        Beware: differences of unsigned integers wrap around instead of getting negative.
    :type allow_unsigned: bool
    :param obj_to_category: whether to convert object and string columns to the category dtype,
        if fewer than half of their values are distinct and all have the same type.
        Missing values are unified to NaN.
    :type obj_to_category: bool
    :param datetime_features: names of columns to parse as datetime
    :type datetime_features: Optional[Sequence[str]]
    :param print_stats: whether to print memory usage statistics
    :type print_stats: bool

    :return: dataset with the column dtypes adjusted; ``df`` itself if ``inplace``
    :rtype: pd.DataFrame
    :raises ValueError: If the column names are not unique
    """
    if not df.columns.is_unique:
        raise ValueError("The column names of the dataframe must be unique.")

    if print_stats:
        start_mem = df.memory_usage(deep=True).sum() / 1024**2
        print(f"Memory usage of dataframe is {start_mem:.2f} MB")

    if not inplace:
        df = df.copy()

    cols: list[Any] = list(subset) if subset is not None else df.columns.tolist()
    datetime_cols = set(datetime_features) if datetime_features is not None else set()

    for col in cols:
        series = df[col]
        dtype = series.dtype
        if col in datetime_cols:
            df[col] = pd.to_datetime(series)
        elif isinstance(dtype, np.dtype) and dtype.kind in "iu":
            if len(series) > 0:
                df[col] = _downcast_integers(series, allow_unsigned)
        elif dtype == np.float64 and isinstance(dtype, np.dtype):
            if allow_float32:
                df[col] = _downcast_floats(series)
        elif obj_to_category and (
            pd.api.types.is_object_dtype(dtype) or isinstance(dtype, pd.StringDtype)
        ):
            df[col] = _convert_to_category(series)

    if print_stats:
        end_mem = df.memory_usage(deep=True).sum() / 1024**2
        print(f"Memory usage after optimization is: {end_mem:.3f} MB")
        pct_decrease = 100 * (start_mem - end_mem) / start_mem if start_mem > 0 else 0.0
        print(f"Decreased by {pct_decrease:.1f}%")

    return df
