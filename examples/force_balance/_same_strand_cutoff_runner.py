"""
Multi-seed simulations of the effect of the ``same_strand_cutoff``.

This module is prefixed with an underscore so Sphinx-Gallery ignores it when
building documentation.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import math
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.special import erf

_EXAMPLES_DIR = str(Path(__file__).resolve().parents[1])
if _EXAMPLES_DIR not in sys.path:
    sys.path.insert(0, _EXAMPLES_DIR)

from _example_cache import (  # noqa: E402
    configure_process_threading,
    resolve_max_workers,
    worker_process_initializer,
)
from pylimer_tools.io.bead_spring_parameter_provider import (  # noqa: E402
    ParameterType,
    get_parameters_for_polymer,
)
import pylimer_tools_cpp as pt  # noqa: E402

CONVERSION = 0.95
#: Strand lengths and number of strands. The boxes are thicker than three times
#: the root-mean-square end-to-end distance of the strands.
SYSTEMS: Tuple[Tuple[int, int], ...] = ((20, 600), (50, 700), (200, 1100))
#: The last one excludes all pairs on the same strand.
CUTOFFS: Tuple[float, ...] = (1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, math.inf)
#: Lower edges of the separations for which the pairs are removed, and the end.
SEPARATION_EDGES: Tuple[int, ...] = (1, 2, 3, 5, 9, 17, 33, 65, 200)
#: Strand length for G' and G'', and for which cutoffs to compute them.
SPECTRUM_STRAND_LENGTH = 50
SPECTRUM_CUTOFFS: Tuple[float, ...] = (1.0, 3.0, 10.0, math.inf)
FREQUENCIES = np.logspace(-5, 1, 61)


@dataclass(frozen=True)
class PdmsParams:
    """Gaussian bead-spring parameters of PDMS, in the units of the simulation."""

    bead_distance: float
    mean_squared_bead_distance: float
    r02: float
    sampling_cutoff: float
    entanglement_density: float
    bead_density: float
    gamma_conversion: float


def load_pdms_params() -> PdmsParams:
    """Load the parameters of PDMS for Gaussian strands."""
    params = get_parameters_for_polymer("PDMS", parameter_type=ParameterType.GAUSSIAN)
    length_unit = params.get("distance_units")
    return PdmsParams(
        bead_distance=float(params.get("<b>").to(length_unit).magnitude),
        mean_squared_bead_distance=float(
            params.get("<b^2>").to(length_unit**2).magnitude
        ),
        r02=float(params.get("R02").to(length_unit**2).magnitude),
        sampling_cutoff=float(params.get_sampling_cutoff()),
        entanglement_density=float(params.get_entanglement_density()),
        bead_density=float(params.get_bead_density()),
        gamma_conversion=float(
            params.get_gamma_conversion_factor().to("MPa").magnitude
        ),
    )


def predict_contacts_per_bead(
    separations: np.ndarray, strand_length: int, pdms: PdmsParams
) -> np.ndarray:
    """
    Mean number of beads of the same strand within the sampling cutoff of a bead.

    Two beads of a Gaussian strand, separated by :math:`m` bonds, are closer than
    :math:`r_c` with the probability
    :math:`\\mathrm{erf}(a) - 2 a e^{-a^2} / \\sqrt{\\pi}`, where
    :math:`a = r_c / \\sqrt{2 m \\langle b^2 \\rangle / 3}`.

    :param separations: The contour separations :math:`m`
    :param strand_length: The number of beads per strand
    :param pdms: The parameters of the polymer
    :return: The number of contacts for each separation
    """
    a = pdms.sampling_cutoff / np.sqrt(
        2.0 * separations * pdms.mean_squared_bead_distance / 3.0
    )
    probability = erf(a) - 2.0 * a * np.exp(-(a**2)) / math.sqrt(math.pi)
    partners_per_bead = 2.0 * np.clip(1.0 - separations / strand_length, 0.0, None)
    return partners_per_bead * probability


def predict_inter_strand_contacts(pdms: PdmsParams) -> float:
    """Mean number of beads of other strands within the sampling cutoff of a bead."""
    return pdms.bead_density * 4.0 / 3.0 * math.pi * pdms.sampling_cutoff**3


def predict_same_strand_fraction(
    same_strand_cutoff: float, strand_length: int, pdms: PdmsParams
) -> float:
    """Expected fraction of sampled pairs with both beads on the same strand."""
    separations = np.arange(1, strand_length)
    separations = separations[separations >= same_strand_cutoff]
    same = float(np.sum(predict_contacts_per_bead(separations, strand_length, pdms)))
    return same / (same + predict_inter_strand_contacts(pdms))


def generate_network(
    strand_length: int, n_strands: int, seed: int, pdms: PdmsParams
) -> Tuple[pt.MCUniverseGenerator, float]:
    """Generate an end-linked, tetrafunctional network, and return it and its volume."""
    n_crosslinkers = n_strands // 2
    volume = (n_strands * strand_length + n_crosslinkers) / pdms.bead_density
    box_length = volume ** (1.0 / 3.0)
    generator = pt.MCUniverseGenerator(box_length, box_length, box_length)
    generator.set_seed(seed)
    generator.config_nr_of_mc_steps(0)
    generator.set_bead_distance(pdms.bead_distance)
    generator.set_mean_squared_bead_distance(pdms.mean_squared_bead_distance)
    generator.add_strands(n_strands, [strand_length] * n_strands)
    generator.add_crosslinkers(n_crosslinkers, 4)
    generator.link_strands_to_conversion(CONVERSION)
    return generator, volume


def get_contour_separations(
    entanglements: pt.StrandPairEntanglements, universe: pt.CrosslinkerUniverse
) -> np.ndarray:
    """
    Number of bonds between the two beads of each pair, 0 for different strands.

    As for the ``same_strand_cutoff``, the shorter way counts for primary loops.
    """
    strand_1 = np.asarray(entanglements.strand_idx_1, dtype=np.int64)
    strand_2 = np.asarray(entanglements.strand_idx_2, dtype=np.int64)
    bead_1 = np.asarray(entanglements.bead_idx_1, dtype=np.int64)
    bead_2 = np.asarray(entanglements.bead_idx_2, dtype=np.int64)
    strand_from = np.asarray(universe.strand_from)[strand_1]
    strand_to = np.asarray(universe.strand_to)[strand_1]
    n_bonds = np.asarray(universe.beads_in_strand, dtype=np.int64)[strand_1] + 1

    separations = np.abs(bead_1 - bead_2)
    is_loop = (strand_from == strand_to) & (strand_from >= 0)
    separations = np.where(
        is_loop, np.minimum(separations, n_bonds - separations), separations
    )
    return np.where(strand_1 == strand_2, separations, 0)


def select_entanglements(
    entanglements: pt.StrandPairEntanglements, keep: np.ndarray
) -> pt.StrandPairEntanglements:
    """Copy only those entanglements for which ``keep`` is True."""
    selected = pt.StrandPairEntanglements()
    for name in (
        "strand_idx_1",
        "strand_idx_2",
        "bead_idx_1",
        "bead_idx_2",
        "alpha_1",
        "alpha_2",
        "x",
        "y",
        "z",
    ):
        setattr(selected, name, np.asarray(getattr(entanglements, name))[keep])
    for name in ("position_1", "position_2", "contour_vector_1", "contour_vector_2"):
        vectors = np.asarray(getattr(entanglements, name)).reshape(-1, 3)
        setattr(selected, name, vectors[keep].ravel())
    return selected


def _simulate_network(
    strand_length: int, n_strands: int, seed: int, pdms: PdmsParams
) -> Dict[str, np.ndarray]:
    """Evaluate all cutoffs for one network."""
    generator, volume = generate_network(strand_length, n_strands, seed, pdms)
    universe = generator.get_crosslinker_universe()
    n_target = round(pdms.entanglement_density * volume)
    scale = pdms.gamma_conversion / volume

    def compute_modulus(
        entanglements: pt.StrandPairEntanglements,
        mode: pt.EntanglementMode = pt.EntanglementMode.MERGED_LINKS,
    ) -> float:
        simulator = generator.get_mehp_simulator(entanglements, entanglement_mode=mode)
        simulator.run()
        return scale * float(np.sum(simulator.get_gamma_factors(pdms.r02)))

    def sample(
        cutoff: float,
        filtering_mode: pt.EntanglementFilteringMode = pt.EntanglementFilteringMode.OMIT_INACTIVE,
    ) -> pt.StrandPairEntanglements:
        return generator.sample_entanglements(
            n_target,
            pdms.sampling_cutoff,
            # a separation cannot exceed the strand length
            same_strand_cutoff=min(cutoff, strand_length + 1.0),
            seed=f"same-strand-{seed}",
            filtering_mode=filtering_mode,
        )

    samples = {cutoff: sample(cutoff) for cutoff in CUTOFFS}
    separations = {
        cutoff: get_contour_separations(entanglements, universe)
        for cutoff, entanglements in samples.items()
    }
    # the theory considers all strands, not only the active ones
    unfiltered = [
        get_contour_separations(
            sample(cutoff, pt.EntanglementFilteringMode.NONE), universe
        )
        for cutoff in CUTOFFS
    ]
    result: Dict[str, np.ndarray] = {
        "same_strand_fraction": np.array([np.mean(s > 0) for s in unfiltered]),
        "separation_histogram": np.bincount(unfiltered[0], minlength=strand_length)
        / len(unfiltered[0]),
        "g_links": np.array([compute_modulus(samples[c]) for c in CUTOFFS]),
        "g_springs": np.array(
            [compute_modulus(samples[c], pt.EntanglementMode.SPRING) for c in CUTOFFS]
        ),
        "g_links_without_same_strand": np.array(
            [
                compute_modulus(select_entanglements(samples[c], separations[c] == 0))
                for c in CUTOFFS
            ]
        ),
    }

    # Loss of the modulus per removed pair, depending on its separation
    all_pairs, all_separations = samples[CUTOFFS[0]], separations[CUTOFFS[0]]
    g_all = result["g_links"][0]

    def compute_loss_per_pair(remove: np.ndarray) -> float:
        if not np.any(remove):
            return math.nan
        g_remaining = compute_modulus(select_entanglements(all_pairs, ~remove))
        return (g_all - g_remaining) / int(np.sum(remove))

    is_removed_reference = np.random.default_rng(seed).random(len(all_pairs)) < 0.05
    loss_reference = compute_loss_per_pair(
        is_removed_reference & (all_separations == 0)
    )
    result["efficiency"] = np.array(
        [
            compute_loss_per_pair((all_separations >= low) & (all_separations < high))
            / loss_reference
            for low, high in zip(SEPARATION_EDGES[:-1], SEPARATION_EDGES[1:])
        ]
    )

    if strand_length == SPECTRUM_STRAND_LENGTH:
        beads = generator.get_universe()
        # the same random vectors for all cutoffs, such that the error cancels
        config = pt.HybridConfig(backend=pt.ComputeBackend.CPU, seed=seed)
        moduli: List[np.ndarray] = []
        for cutoff in SPECTRUM_CUTOFFS:
            pairs = samples[cutoff].to_atom_pair_entanglements(universe).pairs_of_atoms
            analyzer = pt.NormalModeAnalyzer.from_universe(beads, entanglements=pairs)
            storage, loss = analyzer.solve_approx(config).moduli(FREQUENCIES)
            g_eq = result["g_links"][CUTOFFS.index(cutoff)]
            moduli.append(np.array([g_eq + scale * storage, scale * loss]))
        result["spectrum"] = np.array(moduli)
    return result


def run_same_strand_cutoff_study(
    n_repeats: int = 12, max_workers: Optional[int] = None
) -> Dict[str, Any]:
    """
    Simulate networks of different strand lengths with different cutoffs.

    :param n_repeats: The number of networks per strand length
    :param max_workers: The number of processes, all CPU cores by default
    :return: Arrays with the repeats as first axis, suffixed with the strand length
    """
    pdms = load_pdms_params()
    workers = resolve_max_workers(max_workers)
    configure_process_threading(workers)

    data: Dict[str, Any] = {
        "n_repeats": n_repeats,
        "strand_lengths": np.array([system[0] for system in SYSTEMS]),
        "cutoffs": np.array(CUTOFFS),
        "separation_edges": np.array(SEPARATION_EDGES),
        "spectrum_cutoffs": np.array(SPECTRUM_CUTOFFS),
        "spectrum_strand_length": SPECTRUM_STRAND_LENGTH,
        "frequencies": FREQUENCIES,
    }
    with ProcessPoolExecutor(
        max_workers=workers, initializer=worker_process_initializer
    ) as executor:
        futures = {
            strand_length: [
                executor.submit(
                    _simulate_network, strand_length, n_strands, 1 + repeat, pdms
                )
                for repeat in range(n_repeats)
            ]
            for strand_length, n_strands in SYSTEMS
        }
        for strand_length, repeats in futures.items():
            results = [future.result() for future in repeats]
            for key in results[0]:
                data[f"{key}_{strand_length}"] = np.array([r[key] for r in results])
            print(f"  [Same-Strand Cutoff] Completed N = {strand_length}")
    return data
