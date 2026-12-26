"""
This module provides a few functions to read LAMMPS' output files, including:

- log files (thermo output)
- dump files (focusing on the coordinates of atoms)
- data files (the LAMMPS structure)
- averaged data (from :code:`fix ave/time...` or :code:`fix ave/hist...`)
- correlation data (from :code:`fix ave/correlate/...`)

"""

from __future__ import annotations

import os
import re
import warnings
from collections.abc import Sequence
from typing import Optional, Union

import pandas as pd

from pylimer_tools.io.extract_thermo_data import extract_thermo_params
from pylimer_tools.utils.cache_utility import CacheEntry, PathLike
from pylimer_tools.utils.data_utility import apply_to_numeric_ignore_compat
from pylimer_tools_cpp import AtomStyle, Universe, UniverseSequence


def read_log_file(
    filepath: PathLike, lines_to_read_to_detect_header: int = 500000
) -> pd.DataFrame:
    """
    Read a LAMMPS' log (thermo output) file.

    :param filepath: Path to the LAMMPS log file
    :type filepath: PathLike
    :param lines_to_read_to_detect_header: Maximum number of lines to read when detecting the header
    :type lines_to_read_to_detect_header: int
    :return: DataFrame containing the parsed thermo data
    :rtype: pd.DataFrame
    """
    return extract_thermo_params(
        os.fspath(filepath),
        header=None,
        texts_to_read=500000,
        lines_to_read_to_detect_header=lines_to_read_to_detect_header,
    )


def read_dump_file(
    data_file: PathLike,
    dump_file: PathLike,
    atom_style: Optional[Sequence[AtomStyle]] = None,
) -> UniverseSequence:
    """
    Read a file with LAMMPS' dump of snapshots of structures into a Universe.

    :param data_file: Path to the LAMMPS data file containing structure information
    :type data_file: PathLike
    :param dump_file: Path to the LAMMPS dump file containing trajectory information
    :type dump_file: PathLike
    :param atom_style: The atom style(s) used in the data file
    :type atom_style: Optional[Sequence[AtomStyle]]
    :return: Sequence of Universe objects representing the trajectory
    :rtype: UniverseSequence
    """
    u_s = UniverseSequence()
    if atom_style is not None:
        u_s.set_data_file_atom_style(atom_style)
    u_s.initialize_from_dump_file(os.fspath(data_file), os.fspath(dump_file))
    return u_s


def read_data_file(
    structure_file: PathLike, atom_style: Optional[Sequence[AtomStyle]] = None
) -> Universe:
    """
    Read a file with LAMMPS' data type of structure into a Universe.

    :param structure_file: Path to the structure file
    :type structure_file: PathLike
    :param atom_style: The atom style(s) in the structure file (defaults to AtomStyle.ANGLE if None)
    :type atom_style: Optional[Sequence[AtomStyle]]
    :return: Universe object representing the molecular structure
    :rtype: Universe
    :raises FileNotFoundError: If the structure file does not exist
    """
    structure_file_str = os.fspath(structure_file)
    if not os.path.isfile(structure_file_str):
        raise FileNotFoundError(f"Structure-file '{structure_file_str}' not found.")
    u_s = UniverseSequence()
    if atom_style is not None:
        u_s.set_data_file_atom_style(atom_style)
    u_s.initialize_from_data_sequence([structure_file_str])
    universe = u_s.at_index(0)
    del u_s
    return universe


def read_averages_file(
    filepath: PathLike, use_cache: bool = True, sep: str = " "
) -> pd.DataFrame:
    """
    Read a file written by a `fix ave/time` command.

    Uses pandas' read_csv after detecting the columns.

    Important assumption: The first 2 or 3 lines in the file are:
        - comment,
        - then one header indicating the columns,
        - and then either data or potentially a second header, if it is a sectioned file (e.g., from a `fix ave/time ... vector`)

    :param filepath: Path to the averages file
    :type filepath: PathLike
    :param use_cache: Whether to use the cache to speed up reading & writing
    :type use_cache: bool
    :param sep: Delimiter used in the file (default is space)
    :type sep: str
    :return: DataFrame containing the parsed average data
    :rtype: pd.DataFrame
    :raises FileNotFoundError: If the averages file does not exist
    """
    filepath_str = os.fspath(filepath)
    if not os.path.isfile(filepath_str):
        raise FileNotFoundError(f"Averages-file '{filepath_str}' not found.")
    cache = CacheEntry(
        filepath_str, "avg-{}-cache.pickle".format(sep.encode("utf-8").hex())
    )
    header_line = None
    with open(filepath_str, "r") as f:
        line0 = f.readline()
        line1 = f.readline()
        line2 = f.readline()

        if line2.startswith("#"):
            return read_sectioned_averages_file(filepath_str, use_cache=use_cache)

        header_line = line1 if line1.startswith("#") else line0

    # LAMMPS comments its header, the simulators of this package do not
    nr_of_uncommented_headers = 1 if line0.startswith("OutputStep") else 0
    header_line = header_line.removeprefix("#").strip()

    if use_cache:
        cache_content = cache.load()
        if cache_content is not None:
            return cache_content

    try:
        data = pd.read_csv(
            filepath_str,
            comment="#",
            names=header_line.split(),
            sep=sep,
            skiprows=nr_of_uncommented_headers,
        )
    except pd.errors.EmptyDataError:
        return pd.DataFrame()

    cache.store(data)
    return data


def read_sectioned_averages_file(
    filepath: PathLike, use_cache: bool = True
) -> pd.DataFrame:
    """
    Read a file written by a `fix ave/time` command with multiple sections.

    Use the section delimiter columns together with pandas' groupby()
    to restore the original sections.

    :param filepath: Path to the sectioned averages file
    :type filepath: PathLike
    :param use_cache: Whether to use the cache to speed up reading & writing
    :type use_cache: bool
    :return: DataFrame containing the parsed sectioned data
    :rtype: pd.DataFrame
    :raises FileNotFoundError: If the file does not exist
    :raises ValueError: If the file format is not recognized as a proper sectioned averages file
    """
    filepath_str = os.fspath(filepath)
    if not os.path.isfile(filepath_str):
        raise FileNotFoundError(f"Averages-file '{filepath_str}' not found.")

    cache_suffix = "sectionedavg-cache.pickle"
    cache = CacheEntry(filepath_str, cache_suffix)
    if use_cache:
        cache_content = cache.load()
        if cache_content is not None:
            return cache_content

    data = {}
    with open(filepath_str, "r") as f:
        f.readline()  # discard line 0
        line1 = f.readline()
        line2 = f.readline()

        if not line2.startswith("#"):
            raise ValueError(
                "The file '{}' was not detected to be a proper sectioned averages file.".format(
                    filepath_str
                )
            )

        header_line1 = line1.removeprefix("#").strip()
        header_line2 = line2.removeprefix("#").strip()

        header_line1_split = header_line1.split()
        header_line2_split = header_line2.split()

        if len(header_line1_split) == len(header_line2_split):
            raise ValueError(
                "Cannot read this file, as we cannot distinguish between section header and main data"
            )

        current_data: list[list[str]] = []
        current_key: Optional[str] = None
        for line in f:
            split_line = line.split()
            if current_key is None:
                assert len(split_line) == len(header_line1_split)
                current_key = line
                continue
            if len(split_line) == len(header_line1_split):
                data[current_key] = current_data
                current_data = []
                current_key = line
            else:
                assert len(split_line) == len(header_line2_split)
                current_data.append(split_line)
        if current_key is not None:
            data[current_key] = current_data

    if header_line1_split is None:
        raise ValueError("Did not find a useable header line.")

    all_rows: list[list[str]] = []
    for key, rows in data.items():
        split_key = key.split()
        for row in rows:
            all_rows.append(row + split_key)

    df = pd.DataFrame(all_rows, columns=header_line2_split + header_line1_split)

    # convert all columns of DataFrame
    df = apply_to_numeric_ignore_compat(df)
    cache.store(df)

    return df


def read_histogram_file(filepath: PathLike, use_cache: bool = True) -> pd.DataFrame:
    """
    Read a file written by `fix ave/hist` or similar.

    This is a wrapper around read_sectioned_averages_file for histogram data.

    :param filepath: Path to the histogram file
    :type filepath: PathLike
    :param use_cache: Whether to use the cache to speed up reading & writing
    :type use_cache: bool
    :return: DataFrame containing the parsed histogram data
    :rtype: pd.DataFrame

    :see: :func:`~pylimer_tools.io.read_lammps_output_file.read_sectioned_averages_file`
    """
    return read_sectioned_averages_file(filepath, use_cache)


def read_correlation_file(
    filepath: PathLike, group_key: str = "Timestep", use_cache: bool = True
) -> pd.DataFrame:
    """
    Read a file written by a `fix ave/correlate{/long}` command.

    :param filepath: Path to the correlation file
    :type filepath: PathLike
    :param group_key: The key that denotes a new section
    :type group_key: str
    :param use_cache: Whether to use the cache to speed up reading & writing
    :type use_cache: bool
    :return: DataFrame containing the correlation data. Use the group_key with
             the DataFrame's groupby() to restore the original sections.
    :rtype: pd.DataFrame
    :raises FileNotFoundError: If the correlation file does not exist
    """
    filepath_str = os.fspath(filepath)
    if not os.path.isfile(filepath_str):
        raise FileNotFoundError(f"Correlation-file '{filepath_str}' not found.")

    cache_suffix = "{}-correlation-cache.pickle".format(
        group_key if isinstance(group_key, str) else "g"
    )
    cache = CacheEntry(filepath_str, cache_suffix)
    if use_cache:
        cache_content = cache.load()
        if cache_content is not None:
            return cache_content

    data = {}
    header_line = None
    with open(filepath_str, "r") as f:
        current_data: list[list[Union[str, int]]] = []
        current_key: Optional[str] = None
        header_line = f.readline()
        if header_line.startswith("#"):
            # in LAMMPS files, there is a title line that does not exist in our DPD output,
            # -> this line is needed for LAMMPS
            header_line = f.readline()
        cols = header_line.removeprefix("#").strip().split()
        normal_line_len = len(cols)
        lines_interpreted = 0

        def is_group_key(line: str) -> bool:
            return group_key in line

        for line in f:
            if (line.startswith("#") or len(line.strip()) == 0) and not is_group_key(
                line
            ):
                if lines_interpreted == 0:
                    header_line = line
                continue
            if line == header_line:
                continue
            split = line.removeprefix("#").strip().split()
            if len(split) == 2 or is_group_key(line):
                if current_key is not None and len(current_data) > 0:
                    data[current_key] = current_data
                    current_data = []
                # new key
                current_key = line
            elif len(split) == normal_line_len or normal_line_len is None:
                current_data.append(list(split))
            else:
                raise ValueError(
                    "Did not expect {} splited values on line with content {} in correlation file {}".format(
                        len(split), line, filepath_str
                    )
                )
            lines_interpreted += 1
        if current_key is not None and len(current_data) > 0:
            data[current_key] = current_data

    cols.append(group_key)
    correlated_data_assembled = []
    for key in data.keys():
        assert group_key in str(key)
        compiled_regex = re.compile(r"{}:? ([\d]+)".format(group_key))
        results = compiled_regex.search(key)
        if results is None:
            warnings.warn(
                "Did not find {} with number in {} when reading {}".format(
                    group_key, key, filepath_str
                )
            )
        assert results is not None
        timestep = int(results.group(1))
        for row in data[key]:
            row.append(timestep)
            assert len(row) == len(cols)
            correlated_data_assembled.append(row)

    correlated_data = pd.DataFrame(correlated_data_assembled, columns=cols)
    # convert all columns of DataFrame
    correlated_data = apply_to_numeric_ignore_compat(correlated_data)
    cache.store(correlated_data)

    return correlated_data
