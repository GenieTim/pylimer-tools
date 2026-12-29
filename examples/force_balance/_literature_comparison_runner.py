"""
Force Balance predictions for PDMS networks with a modulus reported in the literature.

This module is prefixed with an underscore so Sphinx-Gallery ignores it when
building documentation.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
import contextlib
from dataclasses import dataclass
from enum import Enum
import hashlib
import io
from pathlib import Path
import sys
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

_EXAMPLES_DIR = str(Path(__file__).resolve().parents[1])
if _EXAMPLES_DIR not in sys.path:
    sys.path.insert(0, _EXAMPLES_DIR)

from _example_cache import (  # noqa: E402
    resolve_max_workers,
    worker_process_initializer,
)
from pylimer_tools.calc.miller_macosko_theory import predict_maximum_p  # noqa: E402
from pylimer_tools.generate_network import prepare_structure_generation  # noqa: E402
from pylimer_tools.io.bead_spring_parameter_provider import (  # noqa: E402
    Parameters,
    ParameterType,
    get_parameters_for_polymer,
)
import pylimer_tools_cpp as pt  # noqa: E402

LITERATURE_CSV = Path(__file__).resolve().parent / "data/pdms_modulus_literature.csv"


class StoichiometryMode(Enum):
    """How the reported stoichiometric imbalance enters the simulation."""

    AS_REPORTED = "as_reported"
    #: Divide by the imbalance at which the authors measured the highest modulus.
    RESCALED = "rescaled"


@dataclass(frozen=True)
class NetworkPrediction:
    """Force Balance result and wall times of one generated network."""

    modulus: float
    n_beads: int
    seconds_generation: float
    seconds_force_balance: float


def load_literature_data() -> pd.DataFrame:
    """Load the synthesis parameters and moduli compiled from the literature."""
    return pd.read_csv(LITERATURE_CSV, dtype={"sample": str})


def fingerprint_inputs(data: pd.DataFrame) -> str:
    """Hash all simulation inputs, to detect a cache that is older than the table."""
    inputs = data.drop(columns="g_mpa").to_csv(index=False)
    return hashlib.sha256(inputs.encode()).hexdigest()


def predict_modulus(
    system: Dict[str, Any],
    mode: StoichiometryMode,
    seed: int,
    n_strands: int,
) -> NetworkPrediction:
    """Generate one network for a row of the literature table and predict its modulus.

    :param system: The row of :func:`load_literature_data`, as a dictionary
    :param mode: Whether to rescale the stoichiometric imbalance
    :param seed: The seed of the network generation and entanglement sampling
    :param n_strands: Half the number of reactive precursor chain ends
    """
    params: Parameters = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)
    length_unit = params.get("distance_units")
    bead_mass: float = params.get("Mw").to("g/mol").magnitude

    def n_beads_of(column: str) -> int:
        mass = system[column]
        return 0 if pd.isna(mass) else max(1, round(mass / bead_mass))

    f: float = system["f"]
    r: float = system["r"]
    w_sol: Optional[float] = None if pd.isna(system["w_sol"]) else system["w_sol"]
    if mode is StoichiometryMode.RESCALED:
        r /= system["r_optimal"]
        w_sol = None  # react to completion instead

    # Composition: `b2` is the fraction of chain ends on bifunctional chains
    n_bifunctional = round(n_strands * system["b2"])
    n_mono_nominal = round(2 * n_strands * (1.0 - system["b2"]))
    impurity = system["bifunctional_impurity"]
    n_impurity = 0 if pd.isna(impurity) else round(impurity * n_mono_nominal)
    n_beads_mono = n_beads_of("mn_monofunctional")
    n_beads_crosslinker = max(1, n_beads_of("mn_crosslinker"))

    n_crosslinkers = round(2 * n_strands * r / f)
    target_p: Optional[float] = None
    if w_sol is None:
        # from the integer counts, slightly reduced, such that it can be reached
        n_ends = 2 * n_bifunctional + n_mono_nominal + n_impurity
        p_max = predict_maximum_p(n_crosslinkers * f / n_ends, int(f)) * (1 - 1e-9)
        target_p = p_max if pd.isna(system["p"]) else min(system["p"], p_max)

    start = time.perf_counter()
    with contextlib.redirect_stdout(io.StringIO()):
        generator: pt.MCUniverseGenerator = prepare_structure_generation(
            params=params,
            target_p=target_p,
            target_wsol=w_sol,
            n_chains_crosslinkers=n_crosslinkers,
            target_f=f if n_beads_crosslinker > 1 else int(f),
            n_beads_per_xlink=n_beads_crosslinker,
            n_chains_1=n_bifunctional,
            n_beads_per_chain_1=n_beads_of("mn_bifunctional"),
            n_chains_2=n_impurity,
            n_beads_per_chain_2=n_beads_mono if n_impurity else 0,
            n_mono_chains=n_mono_nominal - n_impurity,
            n_mono_beads_per_chain=n_beads_mono,
            # more functional sites than beads require several sites per bead
            functionalize_discrete=f > n_beads_crosslinker > 1,
            disable_primary_loops=bool(system["disable_primary_loops"]),
            remove_wsol=bool(system["soluble_extracted"]),
            seed=seed,
        )
    seconds_generation = time.perf_counter() - start

    volume: float = generator.get_box().get_volume()
    to_mpa = params.get_gamma_conversion_factor().to("MPa").magnitude / volume
    r02: float = params.get("R02").to(length_unit**2).magnitude
    config = pt.MEHPLinearSolverConfig()
    config.simplification_mode = pt.StructureSimplificationMode.INACTIVE_THEN_X2F

    start = time.perf_counter()
    simulator: pt.MEHPSimulator = generator.get_mehp_simulator(
        nr_of_entanglements_to_sample=int(params.get_entanglement_density() * volume),
        upper_cutoff=params.get_sampling_cutoff(),
        seed=str(seed),
        entanglement_mode=pt.EntanglementMode.MERGED_LINKS,
        crosslinker_type=2,
    )
    simulator.run(config)
    modulus = to_mpa * float(np.sum(simulator.get_gamma_factors(r02)))
    seconds_force_balance = time.perf_counter() - start

    return NetworkPrediction(
        modulus=modulus,
        n_beads=round(volume * params.get_bead_density()),
        seconds_generation=seconds_generation,
        seconds_force_balance=seconds_force_balance,
    )


def run_literature_comparison(
    n_strands: int = 100_000,
    n_repeats: int = 3,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Predict the modulus of every network in the literature table.

    The arrays in the result have the shape ``(mode, system, repeat)``. Systems
    without ``r_optimal`` are ``NaN`` for :attr:`StoichiometryMode.RESCALED`.
    """
    data = load_literature_data()
    systems: List[Dict[str, Any]] = data.to_dict("records")
    modes = list(StoichiometryMode)
    fields = list(NetworkPrediction.__dataclass_fields__)
    shape = (len(modes), len(systems), n_repeats)
    results: Dict[str, np.ndarray] = {name: np.full(shape, np.nan) for name in fields}

    tasks: List[Tuple[int, int, int]] = [
        (m, s, k)
        for m, mode in enumerate(modes)
        for s, system in enumerate(systems)
        for k in range(n_repeats)
        if mode is StoichiometryMode.AS_REPORTED or not pd.isna(system["r_optimal"])
    ]
    workers = resolve_max_workers(max_workers)
    print(f"Predicting {len(tasks)} networks on {workers} workers...")
    with ProcessPoolExecutor(workers, initializer=worker_process_initializer) as pool:
        futures = {
            pool.submit(
                predict_modulus,
                systems[s],
                modes[m],
                seed=1000 * k + s,
                n_strands=n_strands,
            ): (m, s, k)
            for m, s, k in tasks
        }
        for done, future in enumerate(as_completed(futures), start=1):
            prediction = future.result()
            for name in fields:
                results[name][futures[future]] = getattr(prediction, name)
            if done % 25 == 0:
                print(f"  {done}/{len(tasks)}", flush=True)

    return {
        **results,
        "n_workers": np.array(workers),
        "input_fingerprint": np.array(fingerprint_inputs(data)),
    }
