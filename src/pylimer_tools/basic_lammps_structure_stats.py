#!/usr/bin/env python
# cli.py
import statistics

import click

from pylimer_tools.io.read_lammps_output_file import read_data_file


@click.command()
@click.argument(
    "files",
    nargs=-1,
    type=click.Path(exists=True, dir_okay=False, readable=True),
)
def cli(files: tuple[str, ...]) -> None:
    """
    Basic CLI application reading all passed files, outputting some stats on the structures therein

    Arguments:
      - files: list of files to read
    """
    click.echo(f"Processing {len(files)} files")
    try:
        for file_path in files:
            click.echo("\nAnalysing File " + file_path)

            universe = read_data_file(file_path)
            click.echo(
                f"Size: {universe.get_nr_of_atoms()}. Volume: {universe.get_volume()} u^3"
            )
            molecules = universe.get_molecules(2)
            # These are statistics over the means of the molecules (without crosslinkers),
            # in contrast to those over all bonds by universe.compute_bond_length_stats()
            bond_lengths = [m.compute_bond_lengths() for m in molecules]
            mean_bond_lengths = [bl.mean() for bl in bond_lengths if len(bl) > 0]
            non_none_bond_lengths = [b for b in mean_bond_lengths if b > 0]
            if non_none_bond_lengths:
                click.echo(
                    f"Mean bond length: {statistics.mean(non_none_bond_lengths)} u, (min: "
                    f"{min(non_none_bond_lengths)}, max: {max(non_none_bond_lengths)}, "
                    f"median: {statistics.median(non_none_bond_lengths)}) u"
                )
            else:
                click.echo("Mean bond length: n/a (no positive bond lengths)")
            end_to_end_distances = [m.compute_end_to_end_distance() for m in molecules]
            positive_end_to_end_distances: list[float] = [
                e for e in end_to_end_distances if e is not None and e > 0
            ]
            if positive_end_to_end_distances:
                click.echo(
                    "Mean end to end distance: {} u".format(
                        statistics.mean(positive_end_to_end_distances)
                    )
                )
            else:
                click.echo(
                    "Mean end to end distance: n/a (no positive end-to-end distances)"
                )
            click.echo(
                f"For {len(molecules)} molecules of mean length of "
                f"{universe.compute_mean_strand_length(2)} atoms"
            )
    except (ValueError, RuntimeError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo("Arbitrary units used. E.g.: Length: u")


if __name__ == "__main__":
    cli()
