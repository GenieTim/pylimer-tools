#!/usr/bin/env python
# cli.py
import math
import os

import click
import numpy as np

from pylimer_tools.io.read_lammps_output_file import read_data_file
from pylimer_tools_cpp import DataFileWriter


@click.command()
@click.argument(
    "file",
    type=click.Path(exists=True, dir_okay=False, readable=True),
    required=True,
)
@click.argument("max_displacement", default=0.5, type=click.FLOAT)
def cli(file: str, max_displacement: float) -> None:
    """
    Basic CLI application iterating all atoms in a file, displacing them by a bit.

    Arguments:
      - file: The file to read (and write, with prefix "random-displaced-")
      - max_displacement: The maximum displacement along each axis, in either direction
    """
    if not math.isfinite(max_displacement) or max_displacement < 0.0:
        raise click.BadParameter(
            f"max_displacement must be finite and non-negative, got {max_displacement}.",
            param_hint="MAX_DISPLACEMENT",
        )

    try:
        universe = read_data_file(file)

        rng = np.random.default_rng()
        displacements = rng.uniform(
            -max_displacement,
            max_displacement,
            size=(universe.get_nr_of_atoms(), 3),
        )
        universe.displace_atoms(displacements)

        writer = DataFileWriter(universe)

        target_file = os.path.join(
            os.path.dirname(file), "random-displaced-" + os.path.basename(file)
        )
        writer.write_to_file(target_file)
    except (ValueError, RuntimeError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(f"Written file '{target_file}'")


if __name__ == "__main__":
    cli()
