"""
Simulation runner for PDMS topological loop-entanglement detection study.

Compares loop-based Gauss-linking entanglement detection
(``pylimer_tools_cpp.detect_loop_entanglements``) against realistic PDMS
Gaussian bead-spring parameters (``rho_ent ~= 0.0608 nm^-3``,
``d_c ~= 2.59 nm``), Miller-Macosko + Langley theory, and calibrated random
sampling with MEHP force-balance modulus evaluation.

This module is prefixed with an underscore so Sphinx-Gallery ignores it.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pint

_EXAMPLES_DIR = str(Path(__file__).resolve().parents[1])
if _EXAMPLES_DIR not in sys.path:
    sys.path.insert(0, _EXAMPLES_DIR)

from _example_cache import (  # noqa: E402
    compute_ensemble_statistics,
    configure_process_threading,
    resolve_max_workers,
    worker_process_initializer,
)
from pylimer_tools.calc import miller_macosko_theory as mmt  # noqa: E402
from pylimer_tools.io.bead_spring_parameter_provider import (  # noqa: E402
    ParameterType,
    Parameters,
    get_parameters_for_polymer,
)
import pylimer_tools_cpp as pt  # noqa: E402


def _extract_pdms_constants() -> Dict[str, Any]:
    """Extract Gaussian PDMS physical constants and unit conversions."""
    params = get_parameters_for_polymer("PDMS", parameter_type=ParameterType.GAUSSIAN)
    assert isinstance(params, Parameters)
    ureg: pint.UnitRegistry = params.get_unit_registry()
    dist_unit: pint.Quantity = params.get("distance_units")
    temperature: pint.Quantity = params.get("T")
    ge1: pint.Quantity = params.get("Ge")
    b: float = float(params.get("<b>").to(dist_unit).magnitude)
    b2: float = float(params.get("<b^2>").to(dist_unit**2).magnitude)
    r02: float = float(params.get("R02").to(dist_unit**2).magnitude)
    gamma_conv: float = float(params.get_gamma_conversion_factor().to("MPa").magnitude)
    rho_bead: float = float(params.get_bead_density())
    rho_ent: float = float(params.get_entanglement_density())
    d_cutoff: float = float(params.get_sampling_cutoff())
    return {
        "ureg": ureg,
        "dist_unit": dist_unit,
        "temperature": temperature,
        "ge1": ge1,
        "b": b,
        "b2": b2,
        "r02": r02,
        "gamma_conv": gamma_conv,
        "rho_bead": rho_bead,
        "rho_ent": rho_ent,
        "d_cutoff": d_cutoff,
    }


def _generate_pdms_universe(
    box_l: float,
    strand_len: int,
    conversion: float,
    seed: int,
    b: float,
    b2: float,
    rho_bead: float,
    r_stoich: float = 1.0,
    mc_steps: int = 0,
) -> Tuple[pt.Universe, float]:
    """Generate a periodic tetrafunctional PDMS-parameterized Universe."""
    vol = box_l**3
    n_strands = max(8, int(round(rho_bead * vol / (strand_len + 0.5 * r_stoich))))
    n_xlinks = max(4, int(round(0.5 * r_stoich * n_strands)))

    gen = pt.MCUniverseGenerator(box_l, box_l, box_l)
    gen.set_seed(seed)
    gen.config_nr_of_mc_steps(mc_steps)
    gen.set_bead_distance(b)
    gen.set_mean_squared_bead_distance(b2)
    gen.add_strands(n_strands, [strand_len] * n_strands)
    gen.add_crosslinkers(n_xlinks, 4)
    gen.link_strands_to_conversion(conversion)
    universe = gen.get_universe()
    return universe, vol


def _evaluate_mehp_modulus(
    universe: pt.Universe,
    entanglements: pt.AtomPairEntanglements,
    r02: float,
    gamma_conv: float,
    vol: float,
    crosslinker_type: int = 2,
) -> float:
    """Compute equilibrium shear modulus [MPa] with MEHP MERGED_LINKS."""
    cfg = pt.MEHPLinearSolverConfig()
    cfg.simplification_mode = pt.StructureSimplificationMode.INACTIVE_THEN_X2F
    sim = pt.MEHPSimulator(
        universe,
        entanglements,
        crosslinker_type=crosslinker_type,
        entanglement_mode=pt.EntanglementMode.MERGED_LINKS,
        assume_box_large_enough=False,
    )
    sim.run(cfg)
    gamma = float(sim.get_gamma_factor(r02, nr_of_chains=1))
    return float(gamma_conv * gamma / vol)


def _run_conversion_point(
    p: float,
    seed_idx: int,
    box_l: float,
    strand_len: int,
    max_cycle_order: int,
    tight_cutoff: float,
    c: Dict[str, Any],
) -> Dict[str, Any]:
    """Run one (conversion, seed) realization for PDMS using MINIMUM_CYCLE_BASIS."""
    seed = 7100 + int(round(p * 1000)) * 31 + seed_idx
    universe, vol = _generate_pdms_universe(
        box_l=box_l,
        strand_len=strand_len,
        conversion=p,
        seed=seed,
        b=c["b"],
        b2=c["b2"],
        rho_bead=c["rho_bead"],
    )

    t0 = time.perf_counter()
    res_mcb_all = pt.detect_loop_entanglements(
        universe,
        crosslinker_type=2,
        max_cycle_order=max_cycle_order,
        upper_cutoff=-1.0,
        same_strand_cutoff=3.0,
        cycle_mode=pt.LoopCycleMode.MINIMUM_CYCLE_BASIS,
        filtering_mode=pt.EntanglementFilteringMode.OMIT_INACTIVE,
    )
    t_loop = time.perf_counter() - t0

    res_mcb_dc = pt.detect_loop_entanglements(
        universe,
        crosslinker_type=2,
        max_cycle_order=max_cycle_order,
        upper_cutoff=c["d_cutoff"],
        same_strand_cutoff=3.0,
        cycle_mode=pt.LoopCycleMode.MINIMUM_CYCLE_BASIS,
        filtering_mode=pt.EntanglementFilteringMode.OMIT_INACTIVE,
    )

    res_mcb_tight = pt.detect_loop_entanglements(
        universe,
        crosslinker_type=2,
        max_cycle_order=max_cycle_order,
        upper_cutoff=tight_cutoff,
        same_strand_cutoff=3.0,
        cycle_mode=pt.LoopCycleMode.MINIMUM_CYCLE_BASIS,
        filtering_mode=pt.EntanglementFilteringMode.OMIT_INACTIVE,
    )

    n_random_target = max(1, int(round(c["rho_ent"] * vol)))
    ents_rand = pt.randomly_sample_entanglements(
        universe,
        nr_of_samples=n_random_target,
        upper_cutoff=c["d_cutoff"],
        lower_cutoff=0.0,
        minimum_nr_of_samples=0,
        same_strand_cutoff=3.0,
        seed=f"pdms_conv_{seed}",
        crosslinker_type=2,
        ignore_crosslinks=True,
        filtering_mode=pt.EntanglementFilteringMode.OMIT_INACTIVE,
    )

    empty_ents = pt.AtomPairEntanglements()
    g_phantom = _evaluate_mehp_modulus(
        universe, empty_ents, c["r02"], c["gamma_conv"], vol
    )
    g_loop_dc = _evaluate_mehp_modulus(
        universe,
        res_mcb_dc.atom_pair_entanglements,
        c["r02"],
        c["gamma_conv"],
        vol,
    )
    g_loop_tight = _evaluate_mehp_modulus(
        universe,
        res_mcb_tight.atom_pair_entanglements,
        c["r02"],
        c["gamma_conv"],
        vol,
    )
    g_rand = _evaluate_mehp_modulus(universe, ents_rand, c["r02"], c["gamma_conv"], vol)

    return {
        "p": p,
        "seed_idx": seed_idx,
        "rho_unsigned": float(res_mcb_all.nr_of_unsigned_intersections) / vol,
        "rho_linked_pairs": float(res_mcb_all.nr_of_linked_cycle_pairs) / vol,
        "rho_loop_all": float(len(res_mcb_all)) / vol,
        "rho_loop_dc": float(len(res_mcb_dc)) / vol,
        "rho_loop_tight": float(len(res_mcb_tight)) / vol,
        "rho_random": float(len(ents_rand.pairs_of_atoms)) / vol,
        "cycles_mcb": float(res_mcb_all.nr_of_cycles),
        "g_phantom": g_phantom,
        "g_loop_dc": g_loop_dc,
        "g_loop_tight": g_loop_tight,
        "g_rand": g_rand,
        "runtime_s": t_loop,
    }


def _run_basis_comparison_point(
    p: float,
    seed_idx: int,
    box_l: float,
    strand_len: int,
    max_cycle_order: int,
    c: Dict[str, Any],
) -> Dict[str, Any]:
    """Compare GF(2) MINIMUM_CYCLE_BASIS vs MINIMAL_PER_STRAND on compact boxes."""
    seed = 8100 + int(round(p * 1000)) * 29 + seed_idx
    universe, vol = _generate_pdms_universe(
        box_l=box_l,
        strand_len=strand_len,
        conversion=p,
        seed=seed,
        b=c["b"],
        b2=c["b2"],
        rho_bead=c["rho_bead"],
    )

    t0 = time.perf_counter()
    res_mcb = pt.detect_loop_entanglements(
        universe,
        crosslinker_type=2,
        max_cycle_order=max_cycle_order,
        upper_cutoff=c["d_cutoff"],
        same_strand_cutoff=3.0,
        cycle_mode=pt.LoopCycleMode.MINIMUM_CYCLE_BASIS,
        filtering_mode=pt.EntanglementFilteringMode.OMIT_INACTIVE,
    )
    time_mcb = time.perf_counter() - t0

    t1 = time.perf_counter()
    res_ps = pt.detect_loop_entanglements(
        universe,
        crosslinker_type=2,
        max_cycle_order=max_cycle_order,
        upper_cutoff=c["d_cutoff"],
        same_strand_cutoff=3.0,
        cycle_mode=pt.LoopCycleMode.MINIMAL_PER_STRAND,
        filtering_mode=pt.EntanglementFilteringMode.OMIT_INACTIVE,
    )
    time_ps = time.perf_counter() - t1

    return {
        "p": p,
        "seed_idx": seed_idx,
        "rho_mcb": float(len(res_mcb)) / vol,
        "rho_per_strand": float(len(res_ps)) / vol,
        "cycles_mcb": float(res_mcb.nr_of_cycles),
        "cycles_per_strand": float(res_ps.nr_of_cycles),
        "time_mcb": time_mcb,
        "time_per_strand": time_ps,
    }


def _run_chain_length_point(
    strand_len: int,
    seed_idx: int,
    box_l: float,
    conversion: float,
    max_cycle_order: int,
    tight_cutoff: float,
    c: Dict[str, Any],
) -> Dict[str, Any]:
    """Run one (strand_len, seed) realization for PDMS."""
    seed = 9300 + strand_len * 17 + seed_idx
    universe, vol = _generate_pdms_universe(
        box_l=box_l,
        strand_len=strand_len,
        conversion=conversion,
        seed=seed,
        b=c["b"],
        b2=c["b2"],
        rho_bead=c["rho_bead"],
    )

    t0 = time.perf_counter()
    res_all = pt.detect_loop_entanglements(
        universe,
        crosslinker_type=2,
        max_cycle_order=max_cycle_order,
        upper_cutoff=-1.0,
        same_strand_cutoff=3.0,
        cycle_mode=pt.LoopCycleMode.MINIMUM_CYCLE_BASIS,
        filtering_mode=pt.EntanglementFilteringMode.OMIT_INACTIVE,
    )
    t_loop = time.perf_counter() - t0

    res_dc = pt.detect_loop_entanglements(
        universe,
        crosslinker_type=2,
        max_cycle_order=max_cycle_order,
        upper_cutoff=c["d_cutoff"],
        same_strand_cutoff=3.0,
        cycle_mode=pt.LoopCycleMode.MINIMUM_CYCLE_BASIS,
        filtering_mode=pt.EntanglementFilteringMode.OMIT_INACTIVE,
    )

    res_tight = pt.detect_loop_entanglements(
        universe,
        crosslinker_type=2,
        max_cycle_order=max_cycle_order,
        upper_cutoff=tight_cutoff,
        same_strand_cutoff=3.0,
        cycle_mode=pt.LoopCycleMode.MINIMUM_CYCLE_BASIS,
        filtering_mode=pt.EntanglementFilteringMode.OMIT_INACTIVE,
    )

    dists_all = np.asarray(res_all.min_pair_distances, dtype=np.float64)
    return {
        "N": strand_len,
        "seed_idx": seed_idx,
        "rho_loop_all": float(len(res_all)) / vol,
        "rho_loop_dc": float(len(res_dc)) / vol,
        "rho_loop_tight": float(len(res_tight)) / vol,
        "nr_cycles": float(res_all.nr_of_cycles),
        "runtime_s": t_loop,
        "dists": dists_all,
    }


def _compute_mmt_references(
    conversions: np.ndarray,
    strand_len: int,
    c: Dict[str, Any],
) -> Dict[str, np.ndarray]:
    """Compute analytical Miller-Macosko + Langley references for PDMS."""
    ureg: pint.UnitRegistry = c["ureg"]
    dist_unit: pint.Quantity = c["dist_unit"]
    rho_chain_val = c["rho_bead"] / (strand_len + 0.5)
    nu_q = rho_chain_val / (dist_unit**3)

    g_ph_mmt = np.zeros_like(conversions, dtype=np.float64)
    g_en_mmt = np.zeros_like(conversions, dtype=np.float64)
    te_langley = np.zeros_like(conversions, dtype=np.float64)

    for idx, p_val in enumerate(conversions):
        _, beta = mmt.compute_miller_macosko_probabilities(
            r=1.0, p=float(p_val), f=4, b2=1.0
        )
        te_langley[idx] = float(mmt.compute_trapping_factor(beta))
        g_ph_q, g_en_q, _, _ = mmt.compute_modulus_decomposition(
            network=None,
            ureg=ureg,
            r=1.0,
            p=float(p_val),
            f=4,
            nu=nu_q,
            temperature=c["temperature"],
            g_e_1=c["ge1"],
            b2=1.0,
        )
        g_ph_mmt[idx] = float(g_ph_q.to("MPa").magnitude)
        g_en_mmt[idx] = float(g_en_q.to("MPa").magnitude)

    return {
        "g_ph_mmt": g_ph_mmt,
        "g_en_mmt": g_en_mmt,
        "g_tot_mmt": g_ph_mmt + g_en_mmt,
        "te_langley": te_langley,
        "rho_ent_langley": c["rho_ent"] * te_langley,
    }


def run_pdms_loop_entanglement_study(
    max_workers: Optional[int] = None,
) -> Dict[str, np.ndarray]:
    """Run cached multi-seed PDMS loop-entanglement density and MEHP study."""
    c = _extract_pdms_constants()
    c_numeric: Dict[str, float] = {
        "b": float(c["b"]),
        "b2": float(c["b2"]),
        "r02": float(c["r02"]),
        "gamma_conv": float(c["gamma_conv"]),
        "rho_bead": float(c["rho_bead"]),
        "rho_ent": float(c["rho_ent"]),
        "d_cutoff": float(c["d_cutoff"]),
    }
    max_cycle_order = 8
    tight_cutoff = 0.5

    conversions = np.array([0.74, 0.80, 0.86, 0.92, 0.97], dtype=np.float64)
    conv_seeds = 5
    conv_box_l = 18.0
    conv_strand_len = 60

    basis_seeds = 5
    basis_box_l = 13.5

    chain_lengths = np.array([30, 60, 100, 150], dtype=np.int64)
    len_seeds = 5
    len_box_l = 20.0
    len_conv = 0.92

    workers = resolve_max_workers(max_workers)
    configure_process_threading(workers=workers, verbose=True)

    if workers <= 1:
        conv_rows: List[Dict[str, Any]] = [
            _run_conversion_point(
                float(p),
                s,
                conv_box_l,
                conv_strand_len,
                max_cycle_order,
                tight_cutoff,
                c_numeric,
            )
            for p in conversions
            for s in range(conv_seeds)
        ]
        basis_rows: List[Dict[str, Any]] = [
            _run_basis_comparison_point(
                float(p), s, basis_box_l, conv_strand_len, max_cycle_order, c_numeric
            )
            for p in conversions
            for s in range(basis_seeds)
        ]
        len_rows: List[Dict[str, Any]] = [
            _run_chain_length_point(
                int(n), s, len_box_l, len_conv, max_cycle_order, tight_cutoff, c_numeric
            )
            for n in chain_lengths
            for s in range(len_seeds)
        ]
    else:
        with ProcessPoolExecutor(
            max_workers=workers, initializer=worker_process_initializer
        ) as pool:
            conv_futures = [
                pool.submit(
                    _run_conversion_point,
                    float(p),
                    s,
                    conv_box_l,
                    conv_strand_len,
                    max_cycle_order,
                    tight_cutoff,
                    c_numeric,
                )
                for p in conversions
                for s in range(conv_seeds)
            ]
            basis_futures = [
                pool.submit(
                    _run_basis_comparison_point,
                    float(p),
                    s,
                    basis_box_l,
                    conv_strand_len,
                    max_cycle_order,
                    c_numeric,
                )
                for p in conversions
                for s in range(basis_seeds)
            ]
            len_futures = [
                pool.submit(
                    _run_chain_length_point,
                    int(n),
                    s,
                    len_box_l,
                    len_conv,
                    max_cycle_order,
                    tight_cutoff,
                    c_numeric,
                )
                for n in chain_lengths
                for s in range(len_seeds)
            ]
            conv_rows = [fut.result() for fut in conv_futures]
            basis_rows = [fut.result() for fut in basis_futures]
            len_rows = [fut.result() for fut in len_futures]

    out: Dict[str, np.ndarray] = {
        "conversions": conversions,
        "chain_lengths": chain_lengths,
        "rho_ent_pdms": np.array(c["rho_ent"], dtype=np.float64),
        "d_cutoff_pdms": np.array(c["d_cutoff"], dtype=np.float64),
        "tight_cutoff": np.array(tight_cutoff, dtype=np.float64),
        "rho_bead_pdms": np.array(c["rho_bead"], dtype=np.float64),
        "conv_box_l": np.array(conv_box_l, dtype=np.float64),
        "conv_strand_len": np.array(conv_strand_len, dtype=np.int64),
        "conv_seeds": np.array(conv_seeds, dtype=np.int64),
        "basis_box_l": np.array(basis_box_l, dtype=np.float64),
        "basis_seeds": np.array(basis_seeds, dtype=np.int64),
        "len_box_l": np.array(len_box_l, dtype=np.float64),
        "len_conv": np.array(len_conv, dtype=np.float64),
        "len_seeds": np.array(len_seeds, dtype=np.int64),
    }

    mmt_refs = _compute_mmt_references(conversions, conv_strand_len, c)
    out.update(mmt_refs)

    n_c = len(conversions)
    p_to_idx = {float(p): i for i, p in enumerate(conversions)}
    metrics_conv = [
        "rho_unsigned",
        "rho_linked_pairs",
        "rho_loop_all",
        "rho_loop_dc",
        "rho_loop_tight",
        "rho_random",
        "cycles_mcb",
        "g_phantom",
        "g_loop_dc",
        "g_loop_tight",
        "g_rand",
        "runtime_s",
    ]
    for key in metrics_conv:
        mat = np.zeros((n_c, conv_seeds), dtype=np.float64)
        for row in conv_rows:
            mat[p_to_idx[row["p"]], row["seed_idx"]] = row[key]
        stats = compute_ensemble_statistics(mat, axis=1, confidence=0.95)
        out[f"conv_{key}_mean"] = np.asarray(stats["mean"], dtype=np.float64)
        out[f"conv_{key}_std"] = np.asarray(stats["std"], dtype=np.float64)
        out[f"conv_{key}_ci"] = np.asarray(stats["ci"], dtype=np.float64)

    metrics_basis = [
        "rho_mcb",
        "rho_per_strand",
        "cycles_mcb",
        "cycles_per_strand",
        "time_mcb",
        "time_per_strand",
    ]
    for key in metrics_basis:
        mat = np.zeros((n_c, basis_seeds), dtype=np.float64)
        for row in basis_rows:
            mat[p_to_idx[row["p"]], row["seed_idx"]] = row[key]
        stats = compute_ensemble_statistics(mat, axis=1, confidence=0.95)
        out[f"basis_{key}_mean"] = np.asarray(stats["mean"], dtype=np.float64)
        out[f"basis_{key}_std"] = np.asarray(stats["std"], dtype=np.float64)
        out[f"basis_{key}_ci"] = np.asarray(stats["ci"], dtype=np.float64)

    n_l = len(chain_lengths)
    n_to_idx = {int(n): i for i, n in enumerate(chain_lengths)}
    metrics_len = [
        "rho_loop_all",
        "rho_loop_dc",
        "rho_loop_tight",
        "nr_cycles",
        "runtime_s",
    ]
    for key in metrics_len:
        mat = np.zeros((n_l, len_seeds), dtype=np.float64)
        for row in len_rows:
            mat[n_to_idx[row["N"]], row["seed_idx"]] = row[key]
        stats = compute_ensemble_statistics(mat, axis=1, confidence=0.95)
        out[f"len_{key}_mean"] = np.asarray(stats["mean"], dtype=np.float64)
        out[f"len_{key}_std"] = np.asarray(stats["std"], dtype=np.float64)
        out[f"len_{key}_ci"] = np.asarray(stats["ci"], dtype=np.float64)

    out["dists_n60"] = np.concatenate(
        [row["dists"] for row in len_rows if row["N"] == 60]
    )
    out["dists_n150"] = np.concatenate(
        [row["dists"] for row in len_rows if row["N"] == 150]
    )
    return out
