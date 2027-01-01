"""
This module provides a few functions to read output from pylimer_tools_cpp's simulators.
"""

from __future__ import annotations

import os

import pandas as pd

from pylimer_tools.utils.cache_utility import CacheEntry, PathLike
from pylimer_tools.utils.data_utility import apply_to_numeric_ignore_compat

_NON_FINITE_TOKENS: frozenset[str] = frozenset(
    {"nan", "-nan", "+nan", "inf", "-inf", "+inf"}
)


def read_avg_file(filename: PathLike) -> pd.DataFrame:
    """
    Read an averages-output file from one of the simulators shipped with pylimer_tools.

    This function parses the output file format used by pylimer_tools_cpp simulators,
    handling multiple data sections and converting them to a pandas DataFrame.
    The function also caches results to improve performance on subsequent reads.

    :param filename: Path to the averages file to read
    :type filename: PathLike
    :return: DataFrame containing the parsed averages data, grouped by OutputStep if present
    :rtype: pd.DataFrame

    :note: The function automatically filters out lines containing non-finite tokens
           (``nan``, ``-nan``, ``+nan``, ``inf``, ``-inf``, ``+inf``),
           null characters, fewer than 3 columns (2, if the file has only 2),
           or mismatched column counts.
    :note: If an ``OutputStep`` column is present, the returned DataFrame is grouped
           by ``OutputStep``, keeping only the last entry for each step.
    """
    filename_str = os.fspath(filename)
    cache = CacheEntry(filename_str, "my-avg")
    cache_content = cache.load()
    if cache_content is not None:
        return cache_content
    data_frames: list[pd.DataFrame] = []
    with open(filename_str) as f:
        first_line_split = f.readline().removeprefix("#").strip().split()
        if not first_line_split:
            return pd.DataFrame()
        min_nr_of_columns = min(3, len(first_line_split))
        data: list[list[str]] = []
        for line in f:
            if "\x00" in line:
                continue
            stripped_line = line.removeprefix("#").strip()
            if not stripped_line:
                continue
            tokens = stripped_line.split()
            if len(tokens) < min_nr_of_columns:
                continue
            if tokens[0] == first_line_split[0]:
                if data:
                    data_frames.append(pd.DataFrame(data, columns=first_line_split))
                    data = []
                first_line_split = tokens
                min_nr_of_columns = min(3, len(first_line_split))
                continue
            if any(token.lower() in _NON_FINITE_TOKENS for token in tokens):
                continue
            if len(tokens) != len(first_line_split):
                continue
            data.append(tokens)
    if data:
        data_frames.append(pd.DataFrame(data, columns=first_line_split))
    if not data_frames:
        return pd.DataFrame(columns=first_line_split)
    df = pd.concat(data_frames, ignore_index=True)
    result = apply_to_numeric_ignore_compat(df)
    if "OutputStep" in result.columns:
        result = result.groupby("OutputStep", as_index=False).last()
        if result["OutputStep"].duplicated().any():
            raise ValueError(
                f"Duplicate OutputStep entries remained after grouping in '{filename_str}'."
            )
    cache.store(result)
    return result
