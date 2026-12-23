#!/usr/bin/env python
"""
Generate MC Network
===================

Uses an MC procedure to generate a crosslinked polymer network.
"""

import math
import time
import warnings
from typing import Callable, Union

import click
from termcolor import colored

from pylimer_tools.calc.structure_analysis import compute_crosslinker_conversion
from pylimer_tools.io.bead_spring_parameter_provider import (
    Parameters,
    ParameterType,
    get_parameters_for_polymer,
    get_supported_polymer_names,
)
from pylimer_tools_cpp import (
    DataFileWriter,
    EntanglementMode,
    HookeanForceEvaluator,
    MCUniverseGenerator,
    MEHPLinearSolverConfig,
    MEHPNonlinearSolverConfig,
    MEHPSimulator,
    SLESolver,
    SlipMode,
    Universe,
)

###
# Configuration
###
normal_atom_type = 1
crosslink_type = 2
solvent_chain_type = 3
monofunctional_chains_type = 4
###


def print_with_time(message: str) -> None:
    print(
        message
        + " at "
        + time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(time.time())),
        flush=True,
    )


def prepare_structure_generation(
    params: Parameters,
    target_p: Union[float, None] = None,
    target_wsol: Union[float, None] = None,
    n_chains_crosslinkers: int = 0,
    target_f: int = 4,
    n_solvent_chains: int = 0,
    n_beads_per_solvent_chain: int = 0,
    n_chains_1: int = 1000,
    n_beads_per_chain_1: int = 0,
    n_chains_2: int = 0,
    n_beads_per_chain_2: int = 0,
    n_mono_chains: int = 0,
    n_mono_beads_per_chain: int = 0,
    n_beads_per_xlink: int = 1,
    remove_wsol: bool = False,
    functionalize_discrete: bool = False,
    disable_primary_loops: bool = False,
    disable_secondary_loops: bool = False,
    z_score_std_mult: float = 3.0,
    seed: Union[int, None] = None,
    relax_crosslinks: bool = False,
) -> MCUniverseGenerator:
    """
    Set up an MC generator and link the network according to the parameters.

    The generator produces Gaussian bond statistics: only :math:`<b^2>` is taken
    from `params`, the mean bond length follows as
    :math:`\\sqrt{8 <b^2> / (3 \\pi)}`. A warning is issued if that differs
    by more than 10% from the :math:`<b>` of `params`, as is the case for the
    KG_LJ and KUHN parameter types.
    """
    if n_beads_per_xlink < 1:
        raise ValueError("n_beads_per_xlink must be at least 1")
    if target_p is None and target_wsol is None:
        raise ValueError("target_p or target_wsol must be provided")
    if target_p is not None and target_wsol is not None:
        raise ValueError("Only one of target_p and target_wsol should be provided")
    for n_chains, n_beads, name in (
        (n_chains_1, n_beads_per_chain_1, "n_beads_per_chain_1"),
        (n_chains_2, n_beads_per_chain_2, "n_beads_per_chain_2"),
        (n_solvent_chains, n_beads_per_solvent_chain, "n_beads_per_solvent_chain"),
        (n_mono_chains, n_mono_beads_per_chain, "n_mono_beads_per_chain"),
    ):
        if n_chains > 0 and n_beads <= 0:
            raise ValueError(f"{name} must be positive if such chains are requested")

    n_crosslinks = n_chains_crosslinkers

    # the mass is in the segments / bonds
    volume = (
        (n_beads_per_chain_1) * n_chains_1
        + (n_beads_per_chain_2) * n_chains_2
        + (n_mono_beads_per_chain) * n_mono_chains
        + (n_crosslinks * n_beads_per_xlink)
        + (n_solvent_chains * n_beads_per_solvent_chain)
    ) / params.get_bead_density()
    box_l = volume ** (1 / 3)

    # randomly sample chains
    universe_generator = MCUniverseGenerator(box_l, box_l, box_l)
    if seed is not None:
        universe_generator.set_seed(seed)
    universe_generator.set_mean_squared_bead_distance(
        params.get("<b^2>").to(params.get("distance_units") ** 2).magnitude
    )

    if disable_primary_loops:
        universe_generator.config_primary_loop_probability(0.0)
    if disable_secondary_loops:
        universe_generator.config_secondary_loop_probability(0.0)

    mean_bond_length = params.get("<b>").to(params.get("distance_units")).magnitude
    if not math.isclose(
        universe_generator.get_mean_bead_distance(), mean_bond_length, rel_tol=0.1
    ):
        warnings.warn(
            "The generated bonds have Gaussian statistics with <b> = {:.4g}, "
            "not the <b> = {:.4g} of the parameters.".format(
                universe_generator.get_mean_bead_distance(), mean_bond_length
            )
        )
    universe_generator.config_nr_of_mc_steps(0)

    if n_beads_per_xlink <= 1:
        universe_generator.add_crosslinkers(
            nr_of_crosslinkers=n_crosslinks,
            crosslinker_type=crosslink_type,
            crosslinker_functionality=target_f,
        )
    else:
        if functionalize_discrete:
            functionality_per_bead = math.ceil(target_f / n_beads_per_xlink)
            functionalization_probability = (
                target_f / functionality_per_bead / (n_beads_per_xlink)
            )
            universe_generator.add_randomly_functionalized_strands(
                nr_of_strands=n_crosslinks,
                strand_length=[n_beads_per_xlink for _ in range(n_crosslinks)],
                functionalization_probability=functionalization_probability,
                crosslinker_functionality=functionality_per_bead,
            )
        else:
            universe_generator.add_randomly_functionalized_strands(
                nr_of_strands=n_crosslinks,
                strand_length=[n_beads_per_xlink for _ in range(n_crosslinks)],
                functionalization_probability=target_f / n_beads_per_xlink,
                crosslinker_functionality=1,
            )

    if n_mono_chains > 0:
        universe_generator.add_monofunctional_strands(
            n_mono_chains,
            [n_mono_beads_per_chain] * n_mono_chains,
            monofunctional_chains_type,
        )
    universe_generator.add_strands(
        n_chains_1,
        [n_beads_per_chain_1] * n_chains_1,
        strand_atom_type=normal_atom_type,
    )
    if n_chains_2 > 0:
        universe_generator.add_strands(
            n_chains_2,
            [n_beads_per_chain_2] * n_chains_2,
            strand_atom_type=normal_atom_type,
        )
    if n_solvent_chains > 0:
        universe_generator.add_solvent_chains(
            n_solvent_chains,
            n_beads_per_solvent_chain,
            solvent_atom_type=solvent_chain_type,
        )
    universe_generator.use_zscore_max_distance(
        z_score_std_mult,  # * params.get("C_inf").magnitude,
        params.get("<b^2>").to(params.get("distance_units") ** 2).magnitude,
    )

    print_with_time(colored("Linking strands", "grey"))
    if target_p is not None:
        universe_generator.link_strands_to_conversion(
            crosslinker_conversion=target_p,
            c_infinity=1.0,  # params.get("C_inf").magnitude,
        )
    else:
        universe_generator.link_strands_to_soluble_fraction(
            target_wsol,
            c_infinity=1.0,  # params.get("C_inf").magnitude,
        )

    if relax_crosslinks:
        universe_generator.relax_crosslinks()

    if remove_wsol:
        universe_generator.remove_soluble_fraction(True)

    return universe_generator


def _run_mehp_force_balance(
    create_simulator: Callable[[], MEHPSimulator],
    context: str,
) -> MEHPSimulator:
    """Run linear MEHP force balance, falling back to nonlinear relaxation on failure."""
    sim: MEHPSimulator = create_simulator()
    sim.set_force_evaluator(HookeanForceEvaluator(1.0))

    try:
        linear_config: MEHPLinearSolverConfig = MEHPLinearSolverConfig()
        linear_config.solver = SLESolver.DEFAULT
        linear_config.slip_mode = SlipMode.FIXED
        sim.run(linear_config)
    except Exception as e:
        print_with_time(
            colored(
                f"Error during linear MEHP solve {context}: {e}",
                "red",
            )
        )
        sim = create_simulator()
        sim.set_force_evaluator(HookeanForceEvaluator(1.0))
        nonlinear_config: MEHPNonlinearSolverConfig = MEHPNonlinearSolverConfig()
        nonlinear_config.slip_mode = SlipMode.FIXED
        sim.run(nonlinear_config)
    return sim


def is_active_network(
    params: Parameters,
    target_p: Union[float, None] = None,
    target_wsol: Union[float, None] = None,
    n_chains_crosslinkers: int = 0,
    target_f: int = 4,
    n_solvent_chains: int = 0,
    n_beads_per_solvent_chain: int = 0,
    n_chains_1: int = 1000,
    n_beads_per_chain_1: int = 0,
    n_chains_2: int = 0,
    n_beads_per_chain_2: int = 0,
    n_mono_chains: int = 0,
    n_mono_beads_per_chain: int = 0,
    n_beads_per_xlink: int = 1,
    remove_wsol: bool = False,
    functionalize_discrete: bool = False,
    disable_primary_loops: bool = False,
    disable_secondary_loops: bool = False,
    z_score_std_mult: float = 3.0,
    seed: Union[int, None] = None,
    relax_crosslinks: bool = False,
) -> bool:
    """
    Check whether the given network generation parameter choices may result in a network that
    has a modulus > 0.
    """
    try:
        universe_generator = prepare_structure_generation(
            params=params,
            target_p=target_p,
            target_wsol=target_wsol,
            n_chains_crosslinkers=n_chains_crosslinkers,
            target_f=target_f,
            n_solvent_chains=n_solvent_chains,
            n_beads_per_solvent_chain=n_beads_per_solvent_chain,
            n_chains_1=n_chains_1,
            n_beads_per_chain_1=n_beads_per_chain_1,
            n_chains_2=n_chains_2,
            n_beads_per_chain_2=n_beads_per_chain_2,
            n_mono_chains=n_mono_chains,
            n_mono_beads_per_chain=n_mono_beads_per_chain,
            n_beads_per_xlink=n_beads_per_xlink,
            remove_wsol=remove_wsol,
            functionalize_discrete=functionalize_discrete,
            disable_primary_loops=disable_primary_loops,
            disable_secondary_loops=disable_secondary_loops,
            z_score_std_mult=z_score_std_mult,
            seed=seed,
            relax_crosslinks=relax_crosslinks,
        )
    except Exception as e:
        print(f"Error during structure generation for network activity assessment: {e}")
        return False

    sim: MEHPSimulator = _run_mehp_force_balance(
        lambda: universe_generator.get_mehp_simulator(
            entanglement_mode=EntanglementMode.NONE
        ),
        context="to investigate whether network is active",
    )
    return sim.get_nr_of_active_springs() > 1


def generate_structure(
    params: Parameters,
    target_p: Union[float, None] = None,
    target_wsol: Union[float, None] = None,
    n_chains_crosslinkers: int = 0,
    target_f: int = 4,
    n_solvent_chains: int = 0,
    n_beads_per_solvent_chain: int = 0,
    n_chains_1: int = 1000,
    n_beads_per_chain_1: int = 0,
    n_chains_2: int = 0,
    n_beads_per_chain_2: int = 0,
    n_mono_chains: int = 0,
    n_mono_beads_per_chain: int = 0,
    n_beads_per_xlink: int = 1,
    remove_wsol: bool = False,
    functionalize_discrete: bool = False,
    disable_primary_loops: bool = False,
    disable_secondary_loops: bool = False,
    z_score_std_mult: float = 3.0,
    seed: Union[int, None] = None,
    relax_crosslinks: bool = False,
) -> Universe:
    """
    Generate a universe with the given network generation parameter choices.
    """
    universe_generator = prepare_structure_generation(
        params=params,
        target_p=target_p,
        target_wsol=target_wsol,
        n_chains_crosslinkers=n_chains_crosslinkers,
        target_f=target_f,
        n_solvent_chains=n_solvent_chains,
        n_beads_per_solvent_chain=n_beads_per_solvent_chain,
        n_chains_1=n_chains_1,
        n_beads_per_chain_1=n_beads_per_chain_1,
        n_chains_2=n_chains_2,
        n_beads_per_chain_2=n_beads_per_chain_2,
        n_mono_chains=n_mono_chains,
        n_mono_beads_per_chain=n_mono_beads_per_chain,
        n_beads_per_xlink=n_beads_per_xlink,
        remove_wsol=remove_wsol,
        functionalize_discrete=functionalize_discrete,
        disable_primary_loops=disable_primary_loops,
        disable_secondary_loops=disable_secondary_loops,
        z_score_std_mult=z_score_std_mult,
        seed=seed,
        relax_crosslinks=relax_crosslinks,
    )
    print_with_time(colored("Sampling beads", "grey"))
    universe = universe_generator.get_universe()

    # some final additional info
    universe.set_masses(
        {
            crosslink_type: params.get("Mw").magnitude,
            solvent_chain_type: params.get("Mw").magnitude,
            normal_atom_type: params.get("Mw").magnitude,
            monofunctional_chains_type: params.get("Mw").magnitude,
        }
    )

    # validation
    if target_p is not None and n_beads_per_xlink <= 1 and not remove_wsol:
        comp_p = compute_crosslinker_conversion(
            universe, crosslinker_type=crosslink_type, f=target_f
        )
        if not math.isclose(target_p, comp_p, rel_tol=0.05):
            raise ValueError(
                "Wrong crosslinker conversion computed: expected {}, got {}".format(
                    target_p, comp_p
                )
            )
    elif target_wsol is not None and not remove_wsol:
        sim: MEHPSimulator = _run_mehp_force_balance(
            lambda: MEHPSimulator(
                universe,
                crosslinker_type=crosslink_type,
                entanglement_mode=EntanglementMode.NONE,
            ),
            context="to validate soluble weight fraction",
        )
        comp_wsol: float = sim.get_soluble_weight_fraction()
        if not math.isclose(target_wsol, comp_wsol, rel_tol=0.05, abs_tol=0.05):
            raise ValueError(
                "Wrong soluble weight fraction computed: expected {}, got {}".format(
                    target_wsol, comp_wsol
                )
            )

    bond_stats = universe.compute_bond_length_stats()
    print(
        "Bond lengths, squared mean: {}, mean: {} (max: {}, min: {})".format(
            bond_stats.mean_squared_bond_length,
            bond_stats.mean_bond_length,
            bond_stats.max_bond_length,
            bond_stats.min_bond_length,
        )
    )

    # check if bond vectors are normally distributed
    # bond_dir_distances = [a for bs in universe.compute_bond_vectors() for a in bs]
    # assert anderson(
    #     bond_dir_distances
    # ).fit_result.success, "Bond vectors not normally distributed according to Anderson"
    # b_is_normal = normaltest(bond_dir_distances)
    # assert (
    #     b_is_normal.pvalue > 0.05
    # ), "Bond vectors not normally distributed according to D'Agostino and Pearson"

    # assert math.isclose(params.get("<b>").magnitude, np.mean(bond_lengths), rel_tol=0.2)
    # assert math.isclose(
    #     params.get("<b^2>").magnitude, np.mean(np.square(bond_lengths)), rel_tol=0.2
    # )

    # end_to_end_distances = universe.compute_end_to_end_distances(
    #     crosslinker_type=crosslink_type, derive_image_flags=True
    # )
    # if n_mono_chains == 0:
    #     assert math.isclose(
    #         np.mean(np.square(end_to_end_distances)),
    #         n_beads_per_chain * params.get("<b^2>").magnitude,
    #         rel_tol=(
    #             0.05
    #             if (
    #                 (target_p is not None and target_p < 0.98)
    #                 or (target_wsol is not None and target_wsol < 0.05)
    #             )
    #             else 0.1
    #         ),
    #     )
    density = universe.get_nr_of_atoms() / universe.get_volume()
    if not math.isclose(density, params.get_bead_density()):
        raise ValueError(
            "Wrong bead density: expected {}, got {}".format(
                params.get_bead_density(), density
            )
        )

    return universe


@click.command()
@click.option(
    "--polymer-name",
    type=click.Choice(get_supported_polymer_names(), case_sensitive=False),
    default="PDMS",
    help="Name of the polymer to generate the network for",
)
@click.option(
    "--parameter-type",
    type=click.Choice(["GAUSSIAN", "KG_LJ", "KUHN"], case_sensitive=False),
    default="GAUSSIAN",
    help="Type of parameters to use for the polymer model. "
    + "The generated bonds always have Gaussian statistics with the <b^2> of the parameters.",
)
@click.option(
    "--target-p",
    type=float,
    help="Target crosslinker conversion (p). Mutually exclusive with --target-wsol.",
)
@click.option(
    "--target-wsol",
    type=float,
    help="Target soluble fraction (w_sol). Mutually exclusive with --target-p.",
)
@click.option(
    "--n-chains-crosslinkers",
    type=int,
    default=0,
    help="Number of crosslinkers",
)
@click.option(
    "--target-f",
    type=int,
    default=4,
    help="Crosslinker functionality",
)
@click.option(
    "--n-solvent-chains",
    type=int,
    default=0,
    help="Number of solvent chains",
)
@click.option(
    "--n-beads-per-solvent-chain",
    type=int,
    default=0,
    help="Beads per solvent chain",
)
@click.option(
    "--n-chains-1",
    type=int,
    default=1000,
    help="Number of chains",
)
@click.option(
    "--n-beads-per-chain-1",
    type=int,
    default=0,
    help="Beads per chain",
)
@click.option(
    "--n-chains-2",
    type=int,
    default=0,
    help="Number of other chains",
)
@click.option(
    "--n-beads-per-chain-2",
    type=int,
    default=0,
    help="Beads per other chain",
)
@click.option(
    "--n-mono-chains",
    type=int,
    default=0,
    help="Number of monofunctional chains",
)
@click.option(
    "--n-mono-beads-per-chain",
    type=int,
    default=0,
    help="Beads per monofunctional chain",
)
@click.option(
    "--n-beads-per-xlink",
    type=int,
    default=1,
    help="Beads per crosslinker (xlink)",
)
@click.option(
    "--remove-wsol",
    is_flag=True,
    help="Remove soluble fraction after generation",
)
@click.option(
    "--functionalize-discrete/--no-functionalize-discrete",
    default=False,
    help="Functionalize crosslinks discrete. "
    + "Applicable to crosslinkers longer than one bead. "
    + "If enabled, the crosslinker functionality is distributed in discrete chunks. "
    + "If disabled, the crosslinker functionality is distributed randomly across the crosslinker beads.",
)
@click.option(
    "--disable-primary-loops",
    is_flag=True,
    help="Disable primary loops in the network",
)
@click.option(
    "--disable-secondary-loops",
    is_flag=True,
    help="Disable secondary loops in the network",
)
@click.option(
    "--z-score-std-mult",
    type=float,
    default=3.0,
    help="Z-score standard deviation multiplier for max distance",
)
@click.option(
    "--seed",
    type=int,
    default=None,
    help="Seed of the random number generator, for reproducible networks",
)
@click.option(
    "--relax-crosslinks",
    is_flag=True,
    help="Move the crosslinks to their force equilibrium before placing the beads",
)
@click.option(
    "--target-file",
    type=click.Path(),
    required=True,
    help="Output file for the generated network",
)
def cli(
    polymer_name: str,
    parameter_type: str,
    target_p: Union[float, None],
    target_wsol: Union[float, None],
    n_chains_crosslinkers: int,
    target_f: int,
    n_solvent_chains: int,
    n_beads_per_solvent_chain: int,
    n_chains_1: int,
    n_beads_per_chain_1: int,
    n_chains_2: int,
    n_beads_per_chain_2: int,
    n_mono_chains: int,
    n_mono_beads_per_chain: int,
    n_beads_per_xlink: int,
    remove_wsol: bool,
    functionalize_discrete: bool,
    disable_primary_loops: bool,
    disable_secondary_loops: bool,
    z_score_std_mult: float,
    seed: Union[int, None],
    relax_crosslinks: bool,
    target_file: str,
) -> None:
    """
    Generate a crosslinked polymer network using Monte Carlo procedure.

    This command generates a crosslinked polymer network with specified parameters.
    You must specify either --target-p (crosslinker conversion) or --target-wsol
    (soluble fraction), but not both.

    Example:

    \b
        pylimer-generate-network --polymer-name PDMS --target-p 0.8 \\
            --n-chains-crosslinkers 100 --n-chains-1 200 --n-beads-per-chain-1 40 \\
            --seed 1 --target-file network.dat
    """
    # Validate mutually exclusive options
    if target_p is not None and target_wsol is not None:
        raise click.UsageError(
            "Only one of --target-p and --target-wsol should be provided"
        )
    if target_p is None and target_wsol is None:
        raise click.UsageError("Either --target-p or --target-wsol must be provided")

    params = get_parameters_for_polymer(
        polymer_name, parameter_type=ParameterType[parameter_type.upper()]
    )

    universe = generate_structure(
        params=params,
        target_p=target_p,
        target_wsol=target_wsol,
        n_chains_crosslinkers=n_chains_crosslinkers,
        target_f=target_f,
        n_solvent_chains=n_solvent_chains,
        n_beads_per_solvent_chain=n_beads_per_solvent_chain,
        n_chains_1=n_chains_1,
        n_beads_per_chain_1=n_beads_per_chain_1,
        n_chains_2=n_chains_2,
        n_beads_per_chain_2=n_beads_per_chain_2,
        n_mono_chains=n_mono_chains,
        n_mono_beads_per_chain=n_mono_beads_per_chain,
        n_beads_per_xlink=n_beads_per_xlink,
        remove_wsol=remove_wsol,
        functionalize_discrete=functionalize_discrete,
        disable_primary_loops=disable_primary_loops,
        disable_secondary_loops=disable_secondary_loops,
        z_score_std_mult=z_score_std_mult,
        seed=seed,
        relax_crosslinks=relax_crosslinks,
    )

    print_with_time(colored("Structure generation completed", "green"))

    writer = DataFileWriter(universe)
    writer.config_include_angles(True)
    writer.config_crosslinker_type(crosslink_type)
    writer.config_molecule_idx_for_swap(False)
    writer.config_move_into_box(True)
    writer.config_attempt_image_reset(True)
    writer.write_to_file(target_file)
    print_with_time(colored(f"Network written to {target_file}", "green"))


if __name__ == "__main__":
    cli()
