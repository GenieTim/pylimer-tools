import warnings
from typing import Any, Optional, TypeVar

import numpy as np
import pandas as pd

T = TypeVar("T")
DataFrameLike = TypeVar("DataFrameLike")


def apply_to_numeric_ignore_compat(df: pd.DataFrame) -> pd.DataFrame:
    """
    Convert DataFrame columns to numeric when possible.

    This preserves the historical behavior of ``errors='ignore'`` from
    ``pandas.to_numeric`` while remaining compatible with newer pandas versions.

    :param df: DataFrame whose columns should be converted where possible
    :type df: pd.DataFrame
    :return: DataFrame with numeric-like columns converted
    :rtype: pd.DataFrame
    """

    def _convert(series: pd.Series) -> pd.Series:
        try:
            return pd.to_numeric(series, errors="raise")
        except (ValueError, TypeError):
            return series

    return df.apply(_convert)


def get_tail(
    data: T,
    percentage: float = 0.2,
    min_n: int = 25,
    max_percentage: float = 0.5,
) -> T:
    """
    Extract the last few entries of a list, DataFrame, or Series.

    :param data: The list, DataFrame, or Series to extract the last few entries from
    :type data: list or pd.DataFrame or pd.Series or pl.DataFrame or pl.Series
    :param percentage: The fraction of entries to extract, in [0, 1] (default: 0.2)
    :type percentage: float
    :param min_n: The minimum number of entries to extract (default: 25)
    :type min_n: int
    :param max_percentage: The maximum fraction of entries to extract, in [0, 1] (default: 0.5).
        Takes precedence over both ``percentage`` and ``min_n``.
    :type max_percentage: float
    :return: A subset of the input data (of the same type) containing the last entries
        according to the specified criteria
    :raises ValueError: If a fraction is not in [0, 1], or ``min_n`` is negative

    The function returns a subset with at maximum max_percentage,
    at least min_n entries (assuming the initial data is as large),
    but ideally `percentage` many percentage of the last entries.
    """
    for name, value in (("percentage", percentage), ("max_percentage", max_percentage)):
        if not 0 <= value <= 1:
            raise ValueError("{} must be in [0, 1], got {}.".format(name, value))
    if min_n < 0:
        raise ValueError("min_n must not be negative, got {}.".format(min_n))
    n_total = len(data)  # type: ignore[arg-type]
    # the small offset prevents that, e.g., int(0.29 * 100) results in 28
    tail_n = int(min(max(min_n, percentage * n_total), max_percentage * n_total) + 1e-9)
    if hasattr(data, "tail") and callable(data.tail):
        return data.tail(tail_n)  # type: ignore[return-value]
    if tail_n == 0:
        return data[:0]  # type: ignore[index, return-value]
    return data[-tail_n:]  # type: ignore[index, return-value]


def unify_data_stepsizes(
    data: DataFrameLike,
    key: str,
    step_size: Optional[float] = None,
    max_expected_step_size: float = 100,
    tolerance: float = 1e-6,
) -> DataFrameLike:
    """
    Get a DataFrame where all data points have the same step between the values in column given by `key`

    :param data: The DataFrame to unify the step-size for (pandas or polars DataFrame)
    :type data: pd.DataFrame or pl.DataFrame
    :param key: The column name indicating the column containing the step-nr
    :type key: str
    :param step_size: The step size to use for filtering (if None, computed automatically)
    :type step_size: Optional[float]
    :param max_expected_step_size: Used to get a warning if the computed step-size is larger
    :type max_expected_step_size: float
    :param tolerance: How far a value may be from a multiple of the step size to be kept,
        as a fraction of the step size. Not used if both the values and the step size are integers.
    :type tolerance: float
    :return: A DataFrame (of the same type as the input) with a consistent step-size
    :raises ValueError: If ``step_size`` is negative, or ``tolerance`` is not in [0, 0.5)

    NOTE: this function is rather unstable, as it has a few assumptions:
    - steps are modulo stepsize. Breaks e.g. with steps start with 1 and go up by step_size.
    - ideal step-size is max step difference. Breaks e.g. if there is one big gap
    """
    if not 0 <= tolerance < 0.5:
        raise ValueError("tolerance must be in [0, 0.5), got {}.".format(tolerance))
    is_polars = hasattr(data, "filter") and not isinstance(data, pd.DataFrame)
    values: Any = data[key]  # type: ignore[index]
    eps = float(np.finfo(np.float64).eps)

    if step_size is None:
        if len(data) <= 1:  # type: ignore[arg-type]
            return data
        computed = (values.sort() if is_polars else values.sort_values()).diff().max()
        if computed is None or pd.isna(computed):
            return data
        step_size = float(computed)
        if step_size > 0:
            # The rounding error of a difference of two large values adds up over all steps.
            # The largest value is a multiple of the step, and gives the step more accurately.
            largest = float(values.abs().max())
            nr_of_steps = round(largest / step_size)
            if nr_of_steps > 0 and abs(largest / step_size - nr_of_steps) <= min(
                tolerance + 4 * eps * nr_of_steps**2, 0.1
            ):
                step_size = largest / nr_of_steps

    if pd.isna(step_size) or step_size == 0:
        return data
    if step_size < 0:
        raise ValueError("step_size must be positive, got {}.".format(step_size))

    if step_size > max_expected_step_size:
        warnings.warn(
            "Step size {} unexpectedly large, with max expected {}".format(
                step_size, max_expected_step_size
            )
        )

    is_integer_column = (
        values.dtype.is_integer()
        if is_polars
        else pd.api.types.is_integer_dtype(values.dtype)
    )
    if is_integer_column and float(step_size).is_integer():
        mask = (values % int(step_size)) == 0
    else:
        nr_of_steps_per_row = values / step_size
        deviation = (nr_of_steps_per_row - nr_of_steps_per_row.round()).abs()
        mask = deviation <= nr_of_steps_per_row.abs() * (4 * eps) + tolerance
    if is_polars:
        return data.filter(mask)  # type: ignore[attr-defined, return-value]
    return data[mask]  # type: ignore[index, return-value]
