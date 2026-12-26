"""
This module provides a few functions to read output from pylimer_tools_cpp's simulators.
"""

from __future__ import annotations

import os

import pandas as pd

from pylimer_tools.utils.cache_utility import CacheEntry, PathLike
from pylimer_tools.utils.data_utility import apply_to_numeric_ignore_compat


def read_avg_file(filename: PathLike) -> pd.DataFrame:
    """
    Read an averages-output file from one of the simulators shipped with pylimer_tools.

    This function parses the output file format used by pylimer_tools_cpp simulators,
    handling multiple data sections and converting them to a pandas DataFrame.
    The function also caches results to improve performance on subsequent reads.

    :param filename: Path to the averages file to read
    :type filename: PathLike
    :return: DataFrame containing the parsed averages data, grouped by OutputStep
    :rtype: pd.DataFrame

    :note: The function automatically filters out lines containing "-nan" values,
           null characters, or fewer than 3 columns (2, if the file has only 2).
    :note: The returned DataFrame is grouped by OutputStep, keeping only the last
           entry for each step.
    """
    filename_str = os.fspath(filename)
    cache = CacheEntry(filename_str, "my-avg")
    cache_content = cache.load()
    if cache_content is not None:
        return cache_content
    data_frames = []
    with open(filename_str, "r") as f:
        first_line_split = f.readline().removeprefix("#").strip().split()
        min_nr_of_columns = min(3, len(first_line_split))
        data = []
        for line in f:
            if (
                "-nan" in line
                or "\x00" in line
                or len(line.split()) < min_nr_of_columns
            ):
                continue
            stripped_line = line.removeprefix("#").strip()
            if stripped_line.startswith(first_line_split[0]):
                data_frames.append(pd.DataFrame(data, columns=first_line_split))
                first_line_split = stripped_line.split()
                data = []
            elif stripped_line != "":
                data.append(stripped_line.split())
    if not len(data) == 0:
        data_frames.append(pd.DataFrame(data, columns=first_line_split))
    df = pd.concat(data_frames, ignore_index=True)
    result = apply_to_numeric_ignore_compat(df)
    result = result.groupby("OutputStep", as_index=False).last()
    assert not result["OutputStep"].duplicated().any()
    cache.store(result)
    return result
