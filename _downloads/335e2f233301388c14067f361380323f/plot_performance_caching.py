#!/usr/bin/env python
"""
Performance and Caching
=======================

The Python log/table readers (such as
:func:`~pylimer_tools.io.extract_thermo_data.extract_thermo_params`,
:func:`~pylimer_tools.io.read_lammps_output_file.read_averages_file`,
:func:`~pylimer_tools.io.read_lammps_output_file.read_sectioned_averages_file`,
:func:`~pylimer_tools.io.read_lammps_output_file.read_correlation_file`, and
:func:`~pylimer_tools.io.read_pylimer_tools_output_file.read_avg_file`) support
automatic pickle caching via :mod:`pylimer_tools.utils.cache_utility`.

Cache files are written to a user-private directory under the system temp
directory (never next to the input data files). The C++-backed readers
(:func:`~pylimer_tools.io.read_lammps_output_file.read_data_file`,
:func:`~pylimer_tools.io.read_lammps_output_file.read_dump_file`,
:class:`~pylimer_tools_cpp.DataFileReader`,
:class:`~pylimer_tools_cpp.DumpFileReader`, and
:class:`~pylimer_tools_cpp.AveFileReader`) stream directly without automatic
pickle caching.
"""

from pathlib import Path
import shutil
import sys
import tempfile
import time

import matplotlib.pyplot as plt

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.io.extract_thermo_data import extract_thermo_params  # noqa: E402
from pylimer_tools.utils.cache_utility import do_cache, load_cache  # noqa: E402

# Work on a temporary copy and store explicit cache examples inside a temporary
# directory so tracked fixtures under tests/pylimer_tools/fixtures/ are never modified.
fixture_log = find_fixtures_dir() / "log.lammps"

with tempfile.TemporaryDirectory() as tmpdir:
    tmp_path = Path(tmpdir)
    log_copy = tmp_path / "log.lammps"
    shutil.copy2(fixture_log, log_copy)

    # %%
    # :func:`~pylimer_tools.io.extract_thermo_data.extract_thermo_params` is a more
    # elaborate version of :func:`~pylimer_tools.io.read_lammps_output_file.read_log_file`.
    time_start = time.perf_counter()
    thermo_data = extract_thermo_params(str(log_copy), use_cache=False)
    time_no_cache = time.perf_counter() - time_start

    # Demonstrate explicit temp-directory caching with cache_utility
    cache_dir = tmp_path / "cache"
    cache_dir.mkdir()
    do_cache(thermo_data, log_copy, "demo-thermo-cache", tmp_dir=cache_dir)

    time_start = time.perf_counter()
    cached_thermo_data = load_cache(log_copy, "demo-thermo-cache", tmp_dir=cache_dir)
    time_cache = time.perf_counter() - time_start
    assert cached_thermo_data is not None
    assert len(cached_thermo_data) == len(thermo_data)

plt.figure()
plt.bar(["Without Cache", "With Cache"], [time_no_cache, time_cache])
plt.ylabel("Time [s]")
plt.title("Thermo Log Parsing vs. Cached Read")
plt.show()
