#!/usr/bin/env python
"""
Performance and Caching
=======================

All readers support automatic caching for improved performance.
"""

from pathlib import Path
import sys
import time

import matplotlib.pyplot as plt

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.io.extract_thermo_data import extract_thermo_params  # noqa: E402

# Read complete log file
log_file = str(find_fixtures_dir() / "log.lammps")

time_start = time.time()
# %%
# :func:`~pylimer_tools.io.extract_thermo_data.extract_thermo_params` is a more elaborate version of
# :func:`~pylimer_tools.io.read_lammps_output_file.read_log_file`
thermo_data = extract_thermo_params(log_file, use_cache=False)
time_end = time.time()

time_no_cache = time_end - time_start

time_start = time.time()
thermo_data = extract_thermo_params(log_file, use_cache=True)
time_end = time.time()

time_cache = time_end - time_start

plt.figure()
plt.bar(["Without Cache", "With Cache"], [time_no_cache, time_cache])
plt.ylabel("Time [s]")
plt.show()
