#!/usr/bin/env python
# cli.py
import os

import click
import numpy as np

from pylimer_tools.io.read_lammps_output_file import read_data_file
from pylimer_tools_cpp import DataFileWriter


@click.command()
@click.argument("file", type=click.Path(exists=True), required=True)
@click.argument("max_displacement", default=0.5, type=click.FLOAT)
def cli(file: str, max_displacement: float) -> None:
    """
    Basic CLI application iterating all atoms in a file, displacing them by a bit.

    Arguments:
      - file: The file to read (and write, with prefix "random-displaced-")
      - max_displacement: The maximum displacement
    """
    universe = read_data_file(file)

    rng = np.random.default_rng()
    displacements = (
        rng.random((universe.get_nr_of_atoms(), 3)) - 0.5
    ) * max_displacement
    universe.displace_atoms(displacements)

    writer = DataFileWriter(universe)

    target_file = os.path.join(
        os.path.dirname(file), "random-displaced-" + os.path.basename(file)
    )
    writer.write_to_file(target_file)
    click.echo("Written file '{}'".format(target_file))


if __name__ == "__main__":
    cli()
