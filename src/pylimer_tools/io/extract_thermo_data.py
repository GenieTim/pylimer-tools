from __future__ import annotations

import base64
import csv
import hashlib
import io
import os
import re
import warnings
from typing import IO

import pandas as pd

from pylimer_tools.utils.cache_utility import CacheEntry, PathLike

_DECIMAL_NUMBER: re.Pattern[str] = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?")


def _is_numeric_string(test: str) -> bool:
    """
    Check if a string represents a numeric value.

    :param test: String to check
    :type test: str
    :return: True if the string represents a numeric value, False otherwise
    :rtype: bool
    """
    stripped = test.strip()
    if not stripped:
        return False
    try:
        float(stripped)
        return True
    except ValueError:
        return False


def detect_headers(
    file: PathLike, max_nr_of_lines_to_read: int = 1500, use_cache: bool = True
) -> list[str]:
    """
    Read `max_nr_of_lines_to_read` lines from the given file and return all possible header lines.

    Some assumptions are made regarding the columns, e.g., that 75% of them start with a character.

    :param file: The file to search for header lines
    :type file: PathLike
    :param max_nr_of_lines_to_read: The number of lines to read in search for header lines.
                                   Use a negative number to read the whole file.
    :type max_nr_of_lines_to_read: int
    :param use_cache: Whether to read the result from cache or not.
                     The cache is not read if the file changed meanwhile.
    :type use_cache: bool
    :return: List of detected header lines
    :rtype: List[str]
    """
    file_path = os.fspath(file)
    suffix = str(max_nr_of_lines_to_read)
    cache = CacheEntry(file_path, suffix)
    if use_cache:
        cache_content = cache.load()
        if cache_content is not None:
            return cache_content

    lines_read = 0
    previous_line: str | None = None
    prev_tokens: list[str] = []
    results: list[str] = []
    skip_prefixes = (
        "Memory usage per processor",
        "Setting up Verlet run",
        "Dangerous builds",
        "<",
        "Started at",
        "Terminated at",
        "Results reported at",
        "WARNING",
    )
    with open(file_path) as f:
        for line in f:
            line_tokens = line.split()
            if previous_line is not None and len(prev_tokens) > 2:
                prev_hdr_len = (
                    len(previous_line.removeprefix("#").split())
                    if previous_line.startswith("#")
                    else len(prev_tokens)
                )
                if (
                    len(line_tokens) == prev_hdr_len
                    and "..." not in previous_line
                    and not previous_line.startswith(skip_prefixes)
                    and sum(1 for w in prev_tokens if w[0].isalpha())
                    > 0.74 * len(prev_tokens)
                    and sum(1 for w in line_tokens if _is_numeric_string(w))
                    > 0.5 * len(line_tokens)
                ):
                    results.append(previous_line.rstrip())
            previous_line = line
            prev_tokens = line_tokens
            lines_read += 1
            if lines_read > max_nr_of_lines_to_read and max_nr_of_lines_to_read > 0:
                break

    cache.store(results)
    return results


def read_one_group(
    fp: IO[str],
    header: str | list[str],
    min_line_len: int = 4,
    additional_lines_skip: int = 0,
    lines_to_read_till_header: float = 1e3,
) -> io.StringIO | None:
    """
    Read one group of csv lines from the file.

    :param fp: The file pointer to the file to read from
    :type fp: IO[str]
    :param header: The header of the CSV (where to start reading at)
    :type header: Union[str, List[str]]
    :param min_line_len: The minimal length of a line to be accepted as data
    :type min_line_len: int
    :param additional_lines_skip: Number of lines to skip after reading the header
    :type additional_lines_skip: int
    :param lines_to_read_till_header: Maximum number of lines to read until finding the header
    :type lines_to_read_till_header: float
    :return: An in-memory StringIO CSV buffer, or None if no data was read
    :rtype: Optional[io.StringIO]
    """
    if not isinstance(header, (str, list)):
        raise TypeError(
            f"header must be a string or a list of strings, got {type(header).__name__}"
        )
    if len(header) == 0:
        raise ValueError("header must have more than zero characters")
    output_csv = io.StringIO()
    n_lines = 0
    line = fp.readline()
    separator = ", "
    header_len = None
    if isinstance(header, str):
        min_line_len = max(min_line_len, len(header.split()))
    else:
        min_line_len = max(min_line_len, min([len(h.split()) for h in header]))

    def check_skip_line(line: str, header: str) -> bool:
        return bool(line) and not line.startswith(header)

    def check_skip_line_header_list(line: str, header: list[str]) -> bool:
        if not line:
            return False
        for header_line in header:
            if line.startswith(header_line):
                return False
        return True

    skip_line_fun = (
        check_skip_line_header_list if isinstance(header, list) else check_skip_line
    )
    # skip lines up until header (or file ending)
    n_lines_skipped = 0
    while skip_line_fun(line, header) and line.endswith("\n"):  # type: ignore[arg-type]
        line = fp.readline()
        n_lines_skipped += 1
        if (
            n_lines_skipped > lines_to_read_till_header
            and lines_to_read_till_header > 0
        ):
            raise RuntimeError(
                f"Skipped {n_lines_skipped} lines, not encountered any header yet."
            )
    # found header. Take next few lines:
    if not line:
        return None
    header_tokens = line.split()
    header_len = len(header_tokens)
    output_csv.write(separator.join(header_tokens) + "\n")

    skipped_lines = 0
    while line and skipped_lines < additional_lines_skip:
        # skip ${additional_lines_skip} further
        line = fp.readline()
        skipped_lines += 1

    n_lines = 0
    while True:
        line = fp.readline()
        if not line or line.startswith("Loop time of"):
            break
        if len(line) < min_line_len:
            continue
        stripped = line.lstrip()
        if (
            not stripped
            or stripped.startswith(("WARNING", "[", "--"))
            or "src" in line
            or "fene" in line
            or ")" in line  # from ":90)"
        ):
            # skip line due to error, warning or similar
            continue
        tokens = stripped.split()
        if len(tokens) != header_len:
            continue
        if not _is_numeric_string(tokens[0]):
            continue
        output_csv.write(separator.join(tokens) + "\n")
        n_lines += 1

    if n_lines > 0:
        output_csv.seek(0)
        return output_csv
    return None


def get_thermo_cache_name_suffix(
    header: str | list[str] | None = "Step Temp E_pair E_mol TotEng Press",
    texts_to_read: float = 50,
    min_line_len: float = 5,
) -> str:
    """
    Compose a cache file suffix in such a way, that it distinguishes different thermo reader parameters.

    :param header: The header of the CSV (where to start reading at)
    :type header: Union[str, List[str], None]
    :param texts_to_read: The number of times to expect the header
    :type texts_to_read: float
    :param min_line_len: The minimal length of a line to be accepted as data
    :type min_line_len: float
    :return: A string to be used as cache file suffix
    :rtype: str
    """
    header_lines = [header] if isinstance(header, str) else header
    # The header needs to be hashed, as we could get a filename too long error otherwise.
    return "{}-{}-{}-thermo-param-cache.pickle".format(
        hashlib.md5("\n".join(header_lines).encode()).hexdigest()
        if header_lines is not None
        else "",
        texts_to_read,
        min_line_len,
    )


def extract_thermo_params(
    file: PathLike,
    header: str | list[str] | None = "Step Temp E_pair E_mol TotEng Press",
    texts_to_read: int = 50,
    min_line_len: int = 5,
    use_cache: bool = True,
    lines_to_read_to_detect_header: int = int(1e5),
    lines_to_read_till_header: float = -1,
) -> pd.DataFrame:
    """
    Extract the thermodynamic outputs produced for this simulation,
    i.e., in LAMMPS, by the `thermo` command.

    In particular, this function can handle log files,
    handle sections with different columns,
    and handles skipping over warnings as well as broken lines.

    Note: The header parameter can be an array — make sure to pay attention
    when reading a file with different header sections in them.

    :param file: The file path to the file to read from
    :type file: str
    :param header: The header of the CSV (where to start reading at).
                  Can be a string, a list of strings, or None if you want to try the detection.
    :type header: Union[str, List[str], None]
    :param texts_to_read: The number of times to expect the header
    :type texts_to_read: int
    :param min_line_len: The minimal length of a line to be accepted as data
    :type min_line_len: int
    :param use_cache: Whether to read from the cache or not (though it will be written anyway).
                     The cache is not read if the file changed meanwhile.
    :type use_cache: bool
    :param lines_to_read_to_detect_header: The number of lines to read when trying to detect headers
    :type lines_to_read_to_detect_header: int
    :param lines_to_read_till_header: The number of lines that are acceptable to skip
                                     until a header should have been found.
                                     This is useful for (a) finding the header, and
                                     (b) exit early if you are unsure about the header(s)
    :type lines_to_read_till_header: float
    :return: The thermodynamic parameters
    :rtype: pd.DataFrame
    """
    file_path = os.fspath(file)
    df = None

    if header is None:
        header = detect_headers(
            file_path,
            max_nr_of_lines_to_read=(
                lines_to_read_to_detect_header
                if lines_to_read_to_detect_header > 0
                else 1500
            ),
            use_cache=use_cache,
        )
        if len(header) == 0:
            raise RuntimeError(
                "Failed to find suitable header. "
                + "Set a higher value of `lines_to_read_to_detect_header` if the "
                f"file '{file_path}' is appropriate."
            )

    suffix = get_thermo_cache_name_suffix(header, texts_to_read, min_line_len)
    cache = CacheEntry(file_path, suffix)
    if use_cache:
        cache_content = cache.load()
        if cache_content is not None:
            return cache_content

    def csv_buffer_to_df(csv_buffer: io.StringIO) -> pd.DataFrame:
        try:
            return pd.read_csv(
                csv_buffer,
                low_memory=False,
                on_bad_lines="skip",
                quoting=csv.QUOTE_NONE,
            )
        except Exception as e:
            warnings.warn(
                f"Error reading temporary CSV thermo buffer: {e}",
                source=e,
            )
            return pd.DataFrame()

    with open(file_path) as fp:
        tmp_csv_buffer = read_one_group(
            fp,
            header,
            min_line_len=min_line_len,
            lines_to_read_till_header=lines_to_read_till_header,
        )
        n_texts_read = 1
        tmp_csv_buffers: list[io.StringIO] = []
        if tmp_csv_buffer is not None:
            tmp_csv_buffers.append(tmp_csv_buffer)
        while n_texts_read < texts_to_read:
            tmp_csv_buffer = read_one_group(
                fp,
                header,
                min_line_len=min_line_len,
                lines_to_read_till_header=lines_to_read_till_header,
            )
            n_texts_read += 1
            if tmp_csv_buffer is not None:
                tmp_csv_buffers.append(tmp_csv_buffer)
            else:
                break
        if len(tmp_csv_buffers) == 1:
            df = csv_buffer_to_df(tmp_csv_buffers[0])
        elif len(tmp_csv_buffers) > 0:
            df = pd.concat(
                [
                    parsed_df
                    for parsed_df in [csv_buffer_to_df(buf) for buf in tmp_csv_buffers]
                    if not parsed_df.empty
                ],
                ignore_index=True,
            )

    if df is not None:
        df = df.rename(columns=lambda x: x.strip())
    else:
        df = pd.DataFrame()

    cache.store(df)

    return df


def _detect_separator(sample_lines: list[str]) -> str:
    """
    Detect the column separator from the first lines of a file.

    :param sample_lines: Up to two non-empty lines, with comments removed
    :type sample_lines: list[str]
    :return: Detected delimiter character
    :rtype: str
    """
    if not sample_lines:
        return " "

    candidates = ["\t", ";", ",", " "]
    if len(sample_lines) >= 2:
        line1, line2 = sample_lines[0], sample_lines[1]
        for sep in candidates:
            tokens1 = line1.split() if sep == " " else line1.split(sep)
            tokens2 = line2.split() if sep == " " else line2.split(sep)
            if len(tokens1) > 1 and len(tokens1) == len(tokens2):
                return sep

    first_line = sample_lines[0]
    best_sep = " "
    best_sep_count = 0
    for sep in candidates:
        count = first_line.count(sep)
        if count > best_sep_count:
            best_sep_count = count
            best_sep = sep
    return best_sep


def read_multi_section_separated_value_file(
    file: PathLike,
    separator: str | None = None,
    use_cache: bool = True,
    comment: str | None = None,
    skip_err: bool = False,
) -> pd.DataFrame:
    """
    Reads a file with multiple sections that have different headers throughout the file.

    This function handles files with multiple data sections that may have different column structures.
    It automatically detects the separator if not specified and combines all sections into a single DataFrame.

    :param file: Path to the file to read
    :type file: PathLike
    :param separator: Character used to separate values in the file (auto-detected if None)
    :type separator: Optional[str]
    :param use_cache: Whether to use cached results if available
    :type use_cache: bool
    :param comment: Character indicating the start of comments (e.g., "#")
    :type comment: Optional[str]
    :param skip_err: Whether to skip errors when processing sections
    :type skip_err: bool
    :return: Combined DataFrame containing all data from the file
    :rtype: pd.DataFrame

    .. note::
       Particularly useful for reading output files from the DPDSimulator or other
       multi-section files where the structure may change between sections.
    """
    file_path = os.fspath(file)
    suffix = (
        (
            base64.urlsafe_b64encode(comment.encode("utf-8")).decode("utf-8")
            if comment is not None
            else ""
        )
        + "mssv2-"
        + (
            base64.urlsafe_b64encode(separator.encode("utf-8")).decode("utf-8")
            if separator is not None
            else "-any"
        )
    )
    cache = CacheEntry(file_path, suffix)
    if use_cache:
        cache_content = cache.load()
        if cache_content is not None:
            return cache_content

    comment_char = comment if comment is not None else "#"
    if separator is None:
        sample_lines: list[str] = []
        with open(file_path) as f:
            for line in f:
                cleaned = line.split(comment_char, 1)[0].strip()
                if cleaned:
                    sample_lines.append(cleaned)
                    if len(sample_lines) == 2:
                        break
        separator = _detect_separator(sample_lines)

    def split_tokens(line_text: str) -> list[str]:
        if separator == " ":
            return line_text.split()
        return [tok for tok in line_text.split(separator) if tok]

    raw_sections: list[tuple[list[str], list[list[str]]]] = []
    current_headers: list[str] | None = None
    current_rows: list[list[str]] = []
    previous_len = -1

    with open(file_path) as fp:
        for raw_line in fp:
            hash_pos = raw_line.find("#")
            if hash_pos != -1:
                raw_line = raw_line[:hash_pos]
            if comment is not None and comment != "#":
                c_pos = raw_line.find(comment_char)
                if c_pos != -1:
                    raw_line = raw_line[:c_pos]
            cleaned = raw_line.strip()
            tokens = split_tokens(cleaned) if cleaned else [""]
            new_len = len(tokens)
            if new_len != previous_len or (tokens and tokens[0] == "Step"):
                if current_headers is not None:
                    raw_sections.append((current_headers, current_rows))
                previous_len = new_len
                current_headers = tokens
                current_rows = []
            else:
                if current_headers is None:
                    current_headers = tokens
                    current_rows = []
                elif tokens == current_headers or (
                    tokens and tokens[0].startswith("Step")
                ):
                    continue
                else:
                    current_rows.append(tokens)

    if current_headers is not None:
        raw_sections.append((current_headers, current_rows))

    if not raw_sections:
        return pd.DataFrame()

    # Validate sections, collect unified header list and dtypes in memory
    all_headers: list[str] = []
    all_headers_set = set()
    numeric_headers: list[str] = []
    valid_sections: list[tuple[list[str], list[list[str]]]] = []

    for headers, rows in raw_sections:
        if not rows or not headers or (len(headers) == 1 and headers[0] == ""):
            continue
        if sum(1 for h in headers if _is_numeric_string(h)) > 0.5 * len(headers):
            warnings.warn(
                f"CSV file {file_path} has header line {separator.join(headers)}, "
                "which does not seem to be a header."
            )
        first_row = rows[0]
        if len(first_row) != len(headers):
            if skip_err:
                continue
            raise ValueError(
                "Headers and first line do not match in nr of values",
                separator.join(first_row),
                separator.join(headers),
            )
        for i, h in enumerate(headers):
            if h not in all_headers_set:
                if _DECIMAL_NUMBER.fullmatch(first_row[i]):
                    numeric_headers.append(h)
                all_headers_set.add(h)
                all_headers.append(h)
        valid_sections.append((headers, rows))

    if not valid_sections or not all_headers:
        warnings.warn(f"Data file '{file_path}' turned out to be empty")
        return pd.DataFrame()

    # Assemble single tab-delimited in-memory buffer and parse with pandas C engine
    csv_buffer = io.StringIO()
    csv_buffer.write("\t".join(all_headers) + "\n")
    for headers, rows in valid_sections:
        col_index_map = {col: idx for idx, col in enumerate(headers)}
        map_to_col = [col_index_map.get(col, -1) for col in all_headers]
        for row in rows:
            csv_buffer.write(
                "\t".join(row[i] if i != -1 else "NaN" for i in map_to_col) + "\n"
            )

    csv_buffer.seek(0)
    try:
        df = pd.read_csv(
            csv_buffer,
            sep="\t",
            engine="c",
            low_memory=False,  # infer the types from all rows, not per chunk
            na_values=["NaN"],
        )
    except pd.errors.EmptyDataError:
        warnings.warn(f"Data file '{file_path}' turned out to be empty")
        return pd.DataFrame()
    # Broken values in columns that start out with a number shall not go unnoticed.
    # The type itself cannot be told from the first row: integer columns
    # may continue with decimals, or be missing (i.e., NaN) in another section.
    for header in numeric_headers:
        df[header] = pd.to_numeric(df[header], errors="raise")
    cache.store(df)

    return df
