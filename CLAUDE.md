# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

@AGENTS.md

The imported `AGENTS.md` holds the build and test commands, code style rules, git workflow, and the physics and PBC invariants. Read it first. The notes below add the architecture overview and a few commands it leaves out.

## Commands not covered in AGENTS.md

```bash
python bin/dev_install.py                          # editable install, keeps the build dir for incremental C++ rebuilds
python -m unittest tests.pylimer_tools.io.test_unit_styles # single Python test module (dotted path under tests/)
./build-debug/tests/pylimer_tests "Test case name" # single Catch2 test case by name (or "[tag]")
./bin/run-tests-short.sh                           # what CI runs (Python + C++, with coverage)
```

After changing C++ code that Python tests depend on, rebuild and reinstall the extension (`bin/dev_install.py` or `pip install -e .`) before you run the Python tests. If you changed bindings, regenerate the stubs with `./bin/make-stubs.sh`.

## Architecture

The project has two halves that ship as one PyPI package (`pylimer-tools`):

- **`src/pylimer_tools_cpp/`**: the performance-critical C++20 core, exposed to Python as the `pylimer_tools_cpp` extension module. `setup.py` drives CMake to build it, and third-party deps are vendored and built through `vendor/CMakeLists.txt`. The same sources are also compiled into the Catch2 test binary `pylimer_tests` (`tests/CMakeLists.txt`; all `tests/pylimer_tools_cpp/test_*.cpp` go into that one executable).
  - `entities/`: the core data model. `Universe` (a system of atoms plus a bond graph, backed by `UniverseState` / `BondGraph`; igraph is no longer used), `Atom`, `Molecule` (a chain or strand obtained by decomposition), `Box` (orthorhombic, triclinic, or general cell with Voronoi minimum-image PBC), and `UniverseSequence` (lazily loaded time series of universes from LAMMPS data and dump files).
  - `io/`: LAMMPS data, dump, and ave-file parsers and the data-file writer, using memory-mapped, parallel line chunking.
  - `topo/`: graph and topology analysis: decomposition into strands, loops and cycles, active-network and 2-core peeling, entanglement detection, resistance distance.
  - `calc/`: structural statistics, correlators, normal-mode analysis. Some files have macOS-only Metal and Accelerate backends (`*.mm`, `Accelerate*`).
  - `sim/`: simulators. `MEHPNetwork` is the coarse-grained link/spring network that `MEHPSimulator` drives through pluggable `MEHPSolver` implementations (linear system, nonlinear optimization, slip-link relaxation, Metal). Also `DPDSimulator` (with slip-springs), `RouseBrownianSimulator`, and `MCSimulator`.
  - `utils/`: includes `MCUniverseGenerator` (Monte Carlo network generation), AMG and Eigen solver helpers, and logging and timing.
  - `pybind11/`: all Python bindings, one file per area. A new C++ API only reaches Python once it is bound here, and its stubs in `src/pylimer_tools_cpp-stubs/__init__.pyi` are generated, never written by hand.
- **`src/pylimer_tools/`**: the pure-Python layer on top of the extension. CLI entry points (`generate_network.py`, `analyse_networks.py`, `basic_lammps_structure_stats.py`, `displace_randomly.py`, installed as `pylimer-*` console scripts), `calc/` (Miller–Macosko theory, stoichiometry, MEHP helpers), `io/` (LAMMPS thermo and output readers, unit styles, and bead-spring parameters from the bundled `data/everaers_et_al_unit_properties.json`), and `utils/`.

Python tests live in `tests/pylimer_tools/`, mirroring the package layout, with fixtures in `tests/pylimer_tools/fixtures/`. Sphinx docs are in `docs/`. `docs/nomenclature.rst` and `docs/assumptions.rst` are the authoritative definitions of terms like strand, spring, link, and loop. Gallery examples are in `examples/`.

The repository root contains many untracked scratch files, logs, and `build-*/` directories. Ignore them and never stage them.

## Other Guidance

Execute skill `/simplify` after making changes to the code.
