#!/usr/bin/env python3
"""
Smoke test for an installed wheel, run by the publishing workflow.

Unlike the unit tests, which skip what the build does not support, this fails
if the wheel lacks one of the optional compression libraries.
"""

import tempfile
from pathlib import Path

import pylimer_tools.calc  # noqa: F401 (checks the runtime dependencies, too)
from pylimer_tools_cpp import (
    DataFileReader,
    DataFileWriter,
    Universe,
    version_information,
)


def check_data_file_round_trip(path: Path) -> None:
    """Write a small universe to the path, and read it again."""
    universe = Universe(10.0, 10.0, 10.0)
    universe.add_atoms(
        [1, 2], [1, 1], [1.0, 2.0], [1.0, 2.0], [1.0, 2.0], [0, 0], [0, 0], [0, 0]
    )
    universe.add_bonds([1], [2])
    universe.set_masses({1: 1.0})
    DataFileWriter(universe).write_to_file(str(path))

    reader = DataFileReader()
    reader.read(str(path))
    if reader.get_nr_of_atoms() != 2 or reader.get_nr_of_bonds() != 1:
        raise RuntimeError(f"Reading {path.name} returned a different universe.")


def main() -> None:
    print(version_information())
    with tempfile.TemporaryDirectory() as directory:
        for suffix in ("", ".gz", ".zst"):
            check_data_file_round_trip(Path(directory) / f"system.data{suffix}")
            print(f"Data files with suffix '{suffix}' work.")


if __name__ == "__main__":
    main()
