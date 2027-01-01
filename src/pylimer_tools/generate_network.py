#!/usr/bin/env python
"""
Generate MC Network
===================

Uses an MC procedure to generate a crosslinked polymer network.
"""

import math
import time
import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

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
    ChainEquilibrationMode,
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


@dataclass(frozen=True)
class NetworkGenerationConfig:
    """
    Configuration parameters for Monte Carlo polymer network generation.
    """

    target_p: float | None = None
    target_wsol: float | None = None
    n_chains_crosslinkers: int = 0
    target_f: int | float = 4
    n_solvent_chains: int = 0
    n_beads_per_solvent_chain: int = 0
    n_chains_1: int = 1000
    n_beads_per_chain_1: int = 0
    n_chains_2: int = 0
    n_beads_per_chain_2: int = 0
    n_mono_chains: int = 0
    n_mono_beads_per_chain: int = 0
    n_beads_per_xlink: int = 1
    remove_wsol: bool = False
    functionalize_discrete: bool = False
    disable_primary_loops: bool = False
    disable_secondary_loops: bool = False
    z_score_std_mult: float | None = 3.0
    seed: int | None = None
    relax_crosslinks: bool = False

    @property
    def total_beads(self) -> int:
        """The number of beads of the system, before any removal."""
        return (
            self.n_beads_per_chain_1 * self.n_chains_1
            + self.n_beads_per_chain_2 * self.n_chains_2
            + self.n_mono_beads_per_chain * self.n_mono_chains
            + self.n_chains_crosslinkers * self.n_beads_per_xlink
            + self.n_solvent_chains * self.n_beads_per_solvent_chain
        )

    def validate(self) -> None:
        """
        Validate all configuration invariants.

        Raises:
            ValueError: If any parameter violates physical or algorithmic invariants.
        """
        if self.target_p is None and self.target_wsol is None:
            raise ValueError("Either target_p or target_wsol must be provided")
        if self.target_p is not None and self.target_wsol is not None:
            raise ValueError("Only one of target_p and target_wsol should be provided")

        for name, value in (
            ("target_p", self.target_p),
            ("target_wsol", self.target_wsol),
        ):
            if value is not None and (
                isinstance(value, bool)
                or not math.isfinite(value)
                or not (0.0 <= value <= 1.0)
            ):
                raise ValueError(
                    f"{name} must be finite and in [0.0, 1.0], got {value}"
                )

        if isinstance(self.n_beads_per_xlink, bool) or self.n_beads_per_xlink < 1:
            raise ValueError(
                f"n_beads_per_xlink must be at least 1, got {self.n_beads_per_xlink}"
            )

        if (
            isinstance(self.target_f, bool)
            or not math.isfinite(self.target_f)
            or self.target_f <= 0
        ):
            raise ValueError(
                f"target_f must be finite and positive, got {self.target_f}"
            )
        if (
            self.n_beads_per_xlink <= 1
            and isinstance(self.target_f, float)
            and not self.target_f.is_integer()
        ):
            raise ValueError(
                f"target_f must be an integer when n_beads_per_xlink == 1, got {self.target_f}"
            )

        if (
            isinstance(self.n_chains_crosslinkers, bool)
            or self.n_chains_crosslinkers < 0
        ):
            raise ValueError(
                f"n_chains_crosslinkers must be non-negative, got {self.n_chains_crosslinkers}"
            )
        linking_requested: bool = (
            self.target_p is not None and self.target_p > 0.0
        ) or (self.target_wsol is not None and self.target_wsol < 1.0)
        if linking_requested and self.n_chains_crosslinkers <= 0:
            raise ValueError(
                "n_chains_crosslinkers must be positive when linking is requested"
            )

        for n_chains, n_beads, count_name, bead_name in (
            (
                self.n_chains_1,
                self.n_beads_per_chain_1,
                "n_chains_1",
                "n_beads_per_chain_1",
            ),
            (
                self.n_chains_2,
                self.n_beads_per_chain_2,
                "n_chains_2",
                "n_beads_per_chain_2",
            ),
            (
                self.n_solvent_chains,
                self.n_beads_per_solvent_chain,
                "n_solvent_chains",
                "n_beads_per_solvent_chain",
            ),
            (
                self.n_mono_chains,
                self.n_mono_beads_per_chain,
                "n_mono_chains",
                "n_mono_beads_per_chain",
            ),
        ):
            if isinstance(n_chains, bool) or n_chains < 0:
                raise ValueError(f"{count_name} must be non-negative, got {n_chains}")
            if isinstance(n_beads, bool) or n_beads < 0:
                raise ValueError(f"{bead_name} must be non-negative, got {n_beads}")
            if n_chains > 0 and n_beads <= 0:
                raise ValueError(f"{bead_name} must be positive if {count_name} > 0")

        if self.total_beads <= 0:
            raise ValueError("Total number of beads must be positive")

        if self.z_score_std_mult is not None and (
            isinstance(self.z_score_std_mult, bool)
            or not math.isfinite(self.z_score_std_mult)
            or self.z_score_std_mult <= 0.0
        ):
            raise ValueError(
                f"z_score_std_mult must be finite and positive, got {self.z_score_std_mult}"
            )

        max_seed: int = 2**32 - 1
        if self.seed is not None and (
            isinstance(self.seed, bool)
            or not isinstance(self.seed, int)
            or not (0 <= self.seed <= max_seed)
        ):
            raise ValueError(
                f"seed must be an integer in [0, {max_seed}], got {self.seed}"
            )


def _resolve_generation_config(
    config: NetworkGenerationConfig | None, kwargs: dict[str, Any]
) -> NetworkGenerationConfig:
    if config is not None:
        if kwargs:
            raise TypeError(
                "Cannot pass both 'config' and individual generation keyword arguments: "
                + ", ".join(sorted(kwargs))
            )
        return config
    return NetworkGenerationConfig(**kwargs)


def prepare_structure_generation(
    params: Parameters,
    config: NetworkGenerationConfig | None = None,
    **kwargs: Any,
) -> MCUniverseGenerator:
    """
    Set up an MC generator and link the network according to the parameters.

    The generator produces Gaussian bond statistics: only :math:`<b^2>` is taken
    from `params`, the mean bond length follows as
    :math:`\\sqrt{8 <b^2> / (3 \\pi)}`. A warning is issued if that differs
    by more than 10% from the :math:`<b>` of `params`, as is the case for the
    KG_LJ and KUHN parameter types.

    Pass either a :class:`NetworkGenerationConfig` via ``config`` or individual
    configuration fields as keyword arguments (not both).
    """
    cfg: NetworkGenerationConfig = _resolve_generation_config(config, kwargs)
    cfg.validate()

    n_crosslinks: int = cfg.n_chains_crosslinkers

    # the mass is in the segments / bonds
    bead_density: float = params.get_bead_density()
    if not math.isfinite(bead_density) or bead_density <= 0.0:
        raise ValueError(
            f"Bead density must be finite and positive, got {bead_density}"
        )
    volume: float = cfg.total_beads / bead_density
    if not math.isfinite(volume) or volume <= 0.0:
        raise ValueError(f"Simulation volume must be finite and positive, got {volume}")
    box_l: float = volume ** (1 / 3)

    # randomly sample chains
    universe_generator: MCUniverseGenerator = MCUniverseGenerator(box_l, box_l, box_l)
    if cfg.seed is not None:
        universe_generator.set_seed(cfg.seed)
    universe_generator.set_mean_squared_bead_distance(
        params.get("<b^2>").to(params.get("distance_units") ** 2).magnitude
    )

    if cfg.disable_primary_loops:
        universe_generator.config_primary_loop_probability(0.0)
    if cfg.disable_secondary_loops:
        universe_generator.config_secondary_loop_probability(0.0)

    mean_bond_length: float = (
        params.get("<b>").to(params.get("distance_units")).magnitude
    )
    if not math.isclose(
        universe_generator.get_mean_bead_distance(), mean_bond_length, rel_tol=0.1
    ):
        warnings.warn(
            "The generated bonds have Gaussian statistics with <b> = "
            f"{universe_generator.get_mean_bead_distance():.4g}, "
            f"not the <b> = {mean_bond_length:.4g} of the parameters."
        )
    universe_generator.config_chain_equilibration_mode(
        ChainEquilibrationMode.EXACT_GAUSSIAN
    )

    if n_crosslinks == 0:
        pass  # validated: no linking is requested
    elif cfg.n_beads_per_xlink <= 1:
        universe_generator.add_crosslinkers(
            nr_of_crosslinkers=n_crosslinks,
            crosslinker_type=crosslink_type,
            crosslinker_functionality=int(cfg.target_f),
        )
    else:
        if cfg.functionalize_discrete:
            functionality_per_bead: int = math.ceil(
                cfg.target_f / cfg.n_beads_per_xlink
            )
            functionalization_probability: float = (
                cfg.target_f / functionality_per_bead / cfg.n_beads_per_xlink
            )
            universe_generator.add_randomly_functionalized_strands(
                nr_of_strands=n_crosslinks,
                strand_length=[cfg.n_beads_per_xlink for _ in range(n_crosslinks)],
                functionalization_probability=functionalization_probability,
                crosslinker_functionality=functionality_per_bead,
            )
        else:
            # A probability above 1 adds several functional groups per bead
            universe_generator.add_randomly_functionalized_strands(
                nr_of_strands=n_crosslinks,
                strand_length=[cfg.n_beads_per_xlink for _ in range(n_crosslinks)],
                functionalization_probability=cfg.target_f / cfg.n_beads_per_xlink,
                crosslinker_functionality=1,
            )

    if cfg.n_mono_chains > 0:
        universe_generator.add_monofunctional_strands(
            cfg.n_mono_chains,
            [cfg.n_mono_beads_per_chain] * cfg.n_mono_chains,
            monofunctional_chains_type,
        )
    if cfg.n_chains_1 > 0:
        universe_generator.add_strands(
            cfg.n_chains_1,
            [cfg.n_beads_per_chain_1] * cfg.n_chains_1,
            strand_atom_type=normal_atom_type,
        )
    if cfg.n_chains_2 > 0:
        universe_generator.add_strands(
            cfg.n_chains_2,
            [cfg.n_beads_per_chain_2] * cfg.n_chains_2,
            strand_atom_type=normal_atom_type,
        )
    if cfg.n_solvent_chains > 0:
        universe_generator.add_solvent_chains(
            cfg.n_solvent_chains,
            cfg.n_beads_per_solvent_chain,
            solvent_atom_type=solvent_chain_type,
        )
    if cfg.z_score_std_mult is not None:
        universe_generator.use_zscore_max_distance(
            cfg.z_score_std_mult,
            params.get("<b^2>").to(params.get("distance_units") ** 2).magnitude,
        )

    if n_crosslinks == 0:
        return universe_generator

    print_with_time(colored("Linking strands", "grey"))
    if cfg.target_p is not None:
        universe_generator.link_strands_to_conversion(
            crosslinker_conversion=cfg.target_p,
            c_infinity=1.0,
        )
    elif cfg.target_wsol is not None:
        universe_generator.link_strands_to_soluble_fraction(
            soluble_fraction=cfg.target_wsol,
            c_infinity=1.0,
        )
    else:
        raise ValueError("Either target_p or target_wsol must be provided")

    if cfg.relax_crosslinks:
        universe_generator.relax_crosslinks()

    if cfg.remove_wsol:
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
    config: NetworkGenerationConfig | None = None,
    **kwargs: Any,
) -> bool:
    """
    Check whether the given network generation parameter choices may result in a network that
    has a modulus > 0.

    Pass either a :class:`NetworkGenerationConfig` via ``config`` or individual
    configuration fields as keyword arguments (not both).
    """
    cfg: NetworkGenerationConfig = _resolve_generation_config(config, kwargs)
    # an invalid configuration is an error, not an inactive network
    cfg.validate()
    try:
        universe_generator = prepare_structure_generation(params=params, config=cfg)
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
    config: NetworkGenerationConfig | None = None,
    **kwargs: Any,
) -> Universe:
    """
    Generate a universe with the given network generation parameter choices.

    Pass either a :class:`NetworkGenerationConfig` via ``config`` or individual
    configuration fields as keyword arguments (not both).
    """
    cfg: NetworkGenerationConfig = _resolve_generation_config(config, kwargs)
    universe_generator = prepare_structure_generation(params=params, config=cfg)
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
    if cfg.target_p is not None and cfg.n_beads_per_xlink <= 1 and not cfg.remove_wsol:
        comp_p = compute_crosslinker_conversion(
            universe, crosslinker_type=crosslink_type, f=int(cfg.target_f)
        )
        if not math.isclose(cfg.target_p, comp_p, rel_tol=0.05):
            raise ValueError(
                f"Wrong crosslinker conversion computed: expected {cfg.target_p}, got "
                f"{comp_p}"
            )
    elif cfg.target_wsol is not None and not cfg.remove_wsol:
        sim: MEHPSimulator = _run_mehp_force_balance(
            lambda: MEHPSimulator(
                universe,
                crosslinker_type=crosslink_type,
                entanglement_mode=EntanglementMode.NONE,
            ),
            context="to validate soluble weight fraction",
        )
        comp_wsol: float = sim.get_soluble_weight_fraction()
        if not math.isclose(cfg.target_wsol, comp_wsol, rel_tol=0.05, abs_tol=0.05):
            raise ValueError(
                f"Wrong soluble weight fraction computed: expected {cfg.target_wsol}, "
                f"got {comp_wsol}"
            )

    bond_stats = universe.compute_bond_length_stats()
    print(
        f"Bond lengths, squared mean: {bond_stats.mean_squared_bond_length}, mean: "
        f"{bond_stats.mean_bond_length} (max: {bond_stats.max_bond_length}, min: "
        f"{bond_stats.min_bond_length})"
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
            f"Wrong bead density: expected {params.get_bead_density()}, got {density}"
        )

    return universe


_DEFAULT_CONFIG: NetworkGenerationConfig = NetworkGenerationConfig()

_GENERATION_CLI_OPTIONS: tuple[tuple[tuple[str, ...], dict[str, Any]], ...] = (
    (
        ("--target-p",),
        {
            "type": click.FloatRange(0.0, 1.0),
            "default": _DEFAULT_CONFIG.target_p,
            "help": "Target crosslinker conversion (p). Mutually exclusive with --target-wsol.",
        },
    ),
    (
        ("--target-wsol",),
        {
            "type": click.FloatRange(0.0, 1.0),
            "default": _DEFAULT_CONFIG.target_wsol,
            "help": "Target soluble fraction (w_sol). Mutually exclusive with --target-p.",
        },
    ),
    (
        ("--n-chains-crosslinkers",),
        {
            "type": click.IntRange(min=0),
            "default": _DEFAULT_CONFIG.n_chains_crosslinkers,
            "help": "Number of crosslinkers",
        },
    ),
    (
        ("--target-f",),
        {
            "type": click.FloatRange(min=0.0, min_open=True),
            "default": _DEFAULT_CONFIG.target_f,
            "help": "Crosslinker functionality",
        },
    ),
    (
        ("--n-solvent-chains",),
        {
            "type": click.IntRange(min=0),
            "default": _DEFAULT_CONFIG.n_solvent_chains,
            "help": "Number of solvent chains",
        },
    ),
    (
        ("--n-beads-per-solvent-chain",),
        {
            "type": click.IntRange(min=0),
            "default": _DEFAULT_CONFIG.n_beads_per_solvent_chain,
            "help": "Beads per solvent chain",
        },
    ),
    (
        ("--n-chains-1",),
        {
            "type": click.IntRange(min=0),
            "default": _DEFAULT_CONFIG.n_chains_1,
            "help": "Number of chains",
        },
    ),
    (
        ("--n-beads-per-chain-1",),
        {
            "type": click.IntRange(min=0),
            "default": _DEFAULT_CONFIG.n_beads_per_chain_1,
            "help": "Beads per chain",
        },
    ),
    (
        ("--n-chains-2",),
        {
            "type": click.IntRange(min=0),
            "default": _DEFAULT_CONFIG.n_chains_2,
            "help": "Number of other chains",
        },
    ),
    (
        ("--n-beads-per-chain-2",),
        {
            "type": click.IntRange(min=0),
            "default": _DEFAULT_CONFIG.n_beads_per_chain_2,
            "help": "Beads per other chain",
        },
    ),
    (
        ("--n-mono-chains",),
        {
            "type": click.IntRange(min=0),
            "default": _DEFAULT_CONFIG.n_mono_chains,
            "help": "Number of monofunctional chains",
        },
    ),
    (
        ("--n-mono-beads-per-chain",),
        {
            "type": click.IntRange(min=0),
            "default": _DEFAULT_CONFIG.n_mono_beads_per_chain,
            "help": "Beads per monofunctional chain",
        },
    ),
    (
        ("--n-beads-per-xlink",),
        {
            "type": click.IntRange(min=1),
            "default": _DEFAULT_CONFIG.n_beads_per_xlink,
            "help": "Beads per crosslinker (xlink)",
        },
    ),
    (
        ("--remove-wsol",),
        {
            "is_flag": True,
            "default": _DEFAULT_CONFIG.remove_wsol,
            "help": "Remove soluble fraction after generation",
        },
    ),
    (
        ("--functionalize-discrete/--no-functionalize-discrete",),
        {
            "default": _DEFAULT_CONFIG.functionalize_discrete,
            "help": "Functionalize crosslinks discrete. "
            + "Applicable to crosslinkers longer than one bead. "
            + "If enabled, the crosslinker functionality is distributed in discrete chunks. "
            + "If disabled, the crosslinker functionality is distributed randomly across the crosslinker beads.",
        },
    ),
    (
        ("--disable-primary-loops",),
        {
            "is_flag": True,
            "default": _DEFAULT_CONFIG.disable_primary_loops,
            "help": "Disable primary loops in the network",
        },
    ),
    (
        ("--disable-secondary-loops",),
        {
            "is_flag": True,
            "default": _DEFAULT_CONFIG.disable_secondary_loops,
            "help": "Disable secondary loops in the network",
        },
    ),
    (
        ("--z-score-std-mult",),
        {
            "type": click.FloatRange(min=0.0, min_open=True),
            "default": _DEFAULT_CONFIG.z_score_std_mult,
            "help": "Z-score standard deviation multiplier for max distance",
        },
    ),
    (
        ("--seed",),
        {
            "type": click.IntRange(min=0, max=2**32 - 1),
            "default": _DEFAULT_CONFIG.seed,
            "help": "Seed of the random number generator, for reproducible networks",
        },
    ),
    (
        ("--relax-crosslinks",),
        {
            "is_flag": True,
            "default": _DEFAULT_CONFIG.relax_crosslinks,
            "help": "Move the crosslinks to their force equilibrium before placing the beads",
        },
    ),
)


def _apply_cli_options(
    options: Sequence[tuple[tuple[str, ...], dict[str, Any]]],
) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
    def decorator(func: Callable[..., Any]) -> Callable[..., Any]:
        for flags, option_kwargs in reversed(options):
            func = click.option(*flags, **option_kwargs)(func)
        return func

    return decorator


@click.command()
@click.option(
    "--polymer-name",
    type=click.Choice(get_supported_polymer_names(), case_sensitive=False),
    default="PDMS",
    help="Name of the polymer to generate the network for",
)
@click.option(
    "--parameter-type",
    type=click.Choice([pt.name for pt in ParameterType], case_sensitive=False),
    default=ParameterType.GAUSSIAN.name,
    help="Type of parameters to use for the polymer model. "
    + "The generated bonds always have Gaussian statistics with the <b^2> of the parameters.",
)
@_apply_cli_options(_GENERATION_CLI_OPTIONS)
@click.option(
    "--target-file",
    type=click.Path(dir_okay=False),
    required=True,
    help="Output file for the generated network",
)
def cli(
    polymer_name: str,
    parameter_type: str,
    target_file: str,
    **generation_kwargs: Any,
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
    target_p: float | None = generation_kwargs.get("target_p")
    target_wsol: float | None = generation_kwargs.get("target_wsol")
    if target_p is not None and target_wsol is not None:
        raise click.UsageError(
            "Only one of --target-p and --target-wsol should be provided"
        )
    if target_p is None and target_wsol is None:
        raise click.UsageError("Either --target-p or --target-wsol must be provided")

    target_path: Path = Path(target_file)
    parent_dir: Path = target_path.parent
    if not parent_dir.is_dir():
        raise click.BadParameter(
            f"Parent directory '{parent_dir}' does not exist.",
            param_hint="--target-file",
        )

    try:
        config: NetworkGenerationConfig = NetworkGenerationConfig(**generation_kwargs)
        config.validate()

        params: Parameters = get_parameters_for_polymer(
            polymer_name, parameter_type=ParameterType[parameter_type.upper()]
        )

        universe: Universe = generate_structure(params=params, config=config)

        print_with_time(colored("Structure generation completed", "green"))

        writer: DataFileWriter = DataFileWriter(universe)
        writer.config_include_angles(True)
        writer.config_crosslinker_type(crosslink_type)
        writer.config_molecule_idx_for_swap(False)
        writer.config_move_into_box(True)
        writer.config_attempt_image_reset(True)
        writer.write_to_file(target_file)
    except (ValueError, RuntimeError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc

    print_with_time(colored(f"Network written to {target_file}", "green"))


if __name__ == "__main__":
    cli()
