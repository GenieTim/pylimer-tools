Examples
========

The following gallery contains example scripts demonstrating the usage of various features in `pylimer-tools`. 
Each script is designed to illustrate a specific functionality or analysis method available in the library.

Please be aware that the system sizes and simulation trajectory times are not representative of real-world applications.
These examples are primarily for educational purposes and to showcase the capabilities and usage of `pylimer-tools`.

Running the Examples
--------------------

To run the examples, you can execute the scripts directly in your Python environment.
Make sure you have `pylimer-tools` installed and the necessary dependencies are met.
Some examples require specific input files, such as LAMMPS data or output files.
All these files are part of the `pylimer-tools` test suite.
You can either download them from the `GitHub repository <https://github.com/GenieTim/pylimer-tools>`_, 
where you find them in the folder `tests/pylimer_tools/fixtures`,
in which case you will have to adjust the file paths in the examples accordingly,
or you can clone the entire repository and switch to the directory of the example script you want to run.
Then, run the script directly from there.

Cached Study Data
-----------------

Longer ensemble studies load precomputed ``.npz`` results from each suite's ``data/`` directory via ``examples/_example_cache.py`` so documentation builds and interactive inspection stay fast.
To recompute cached study data locally:

- Pass ``--recompute`` on the command line (or set ``PYLIMER_RECOMPUTE_CACHE=1``) when running a cached ``plot_*.py`` script.
- Run a suite's ``data/_recompute_caches.py`` script to regenerate one or more caches in that suite (many accept ``--*-only`` flags).
- Control parallel worker count with ``--workers N`` / ``-j N`` or ``PYLIMER_NUM_WORKERS=N``.
