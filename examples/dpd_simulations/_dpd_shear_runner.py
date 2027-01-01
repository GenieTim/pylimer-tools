"""
Simulation runner for DPD Simple Shear & Triclinic Deformation Rheology.

Provides parallelized, cache-friendly study functions comparing:
1. Simple shear ramp + hold stress relaxation G_shear(t) = sigma_xy(t) / gamma
   up to gamma = 1.0 (exceeding half-box tilt L/2) across melt & f=4 networks
   with and without slip-springs.
2. Normal stress difference N1(t) = sigma_xx - sigma_yy (Poynting effect) and
   combined xy + xz triclinic deformation stress response.
3. Quantitative plateau cross-validation against DPD uniaxial deformation and
   equilibrium MEHP moduli (Gamma-factor and MEHP simple shear).

Note on DPD stress sign convention:
DPDSimulator outputs pressure-positive virial stress (sigma_DPD = -sigma_Cauchy),
so under positive simple shear (x' = x + gamma * y), the Cauchy shear stress is
-STRESS_XY > 0, and N1 = sigma_xx^Cauchy - sigma_yy^Cauchy = -STRESS_NXY > 0.

This module is prefixed with an underscore so Sphinx-Gallery ignores it when
building documentation.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from enum import Enum
import os
from pathlib import Path
import sys
import tempfile
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

_EXAMPLES_DIR = str(Path(__file__).resolve().parents[1])
if _EXAMPLES_DIR not in sys.path:
    sys.path.insert(0, _EXAMPLES_DIR)

from _example_cache import (  # noqa: E402
    compute_ensemble_statistics,
    configure_process_threading,
    resolve_max_workers,
    worker_process_initializer,
)
import pylimer_tools_cpp as pt  # noqa: E402


class ShearCondition(Enum):
    """Simulation condition identifiers for the DPD shear rheology study."""

    MELT_NO_SS = "melt_no_ss"
    MELT_SS = "melt_ss"
    NET_NO_SS = "net_no_ss"
    NET_SS_LOCKED = "net_ss_locked"


@dataclass(frozen=True)
class _ShearConditionSpec:
    """Configuration for a single DPD shear condition."""

    condition: ShearCondition
    is_network: bool
    use_slipsprings: bool
    with_mc: bool


_SPECS: Tuple[_ShearConditionSpec, ...] = (
    _ShearConditionSpec(ShearCondition.MELT_NO_SS, False, False, False),
    _ShearConditionSpec(ShearCondition.MELT_SS, False, True, True),
    _ShearConditionSpec(ShearCondition.NET_NO_SS, True, False, False),
    _ShearConditionSpec(ShearCondition.NET_SS_LOCKED, True, True, True),
)

_RHO_BEAD: float = 3.0
_DPD_A: float = 25.0
_DPD_SIGMA: float = 3.0
_SPRING_K: float = 2.0
_KBT: float = 1.0
_DT: float = 0.05
_SS_FRACTION: float = 0.20

_N_CHAINS_MELT: int = 40
_N_MELT: int = 40
_N_XLINKS: int = 24
_N_STRAND_NET: int = 32
_CONVERSION_P: float = 0.96

_N_STEPS_EQUIL: int = 2000
_N_STEPS_RAMP: int = 200
_N_STEPS_HOLD: int = 6000
_OUTPUT_EVERY: int = 20

_GAMMA_SHEAR: float = 1.0
_GAMMA_TRI_XY: float = 0.75
_GAMMA_TRI_XZ: float = 0.50
_LAMBDA_UNI: float = 1.4

_N_SEEDS: int = 4
_BASE_SEED: int = 7300


def _build_melt(seed: int) -> Tuple[pt.Universe, float]:
    b2_ideal = 3.0 * _KBT / _SPRING_K
    b_ideal = float(np.sqrt(b2_ideal))
    vol = (_N_CHAINS_MELT * _N_MELT) / _RHO_BEAD
    box_l = vol ** (1.0 / 3.0)
    gen = pt.MCUniverseGenerator(box_l, box_l, box_l)
    gen.set_seed(int(seed))
    gen.config_nr_of_mc_steps(0)
    gen.set_bead_distance(b_ideal)
    gen.set_mean_squared_bead_distance(b2_ideal)
    gen.add_solvent_chains(_N_CHAINS_MELT, _N_MELT, solvent_atom_type=1)
    return gen.get_universe(), vol


def _build_network(seed: int) -> Tuple[pt.Universe, float]:
    b2_ideal = 3.0 * _KBT / _SPRING_K
    b_ideal = float(np.sqrt(b2_ideal))
    n_strands = 2 * _N_XLINKS
    n_beads = _N_XLINKS + n_strands * _N_STRAND_NET
    vol = n_beads / _RHO_BEAD
    box_l = vol ** (1.0 / 3.0)
    gen = pt.MCUniverseGenerator(box_l, box_l, box_l)
    gen.set_seed(int(seed))
    gen.config_nr_of_mc_steps(0)
    gen.config_primary_loop_probability(0.0)
    gen.set_bead_distance(b_ideal)
    gen.set_mean_squared_bead_distance(b2_ideal)
    gen.add_crosslinkers(_N_XLINKS, 4, crosslinker_type=2)
    gen.add_strands(n_strands, [_N_STRAND_NET] * n_strands, strand_atom_type=1)
    gen.link_strands_to_conversion(_CONVERSION_P)
    return gen.get_universe(), vol


def _create_equilibrated_dpd(
    universe: pt.Universe,
    seed: int,
    spec: _ShearConditionSpec,
) -> Tuple[pt.DPDSimulator, float]:
    dpd = pt.DPDSimulator(
        universe,
        crosslinker_type=2,
        slipspring_bond_type=9,
        seed=f"shear_dpd_{seed}_{spec.condition.value}",
    )
    dpd.config_assume_box_large_enough()
    dpd.config_a(_DPD_A)
    dpd.config_sigma(_DPD_SIGMA)
    dpd.config_spring_constant(_SPRING_K)
    dpd.config_allow_relocation_in_network(False)
    if spec.use_slipsprings:
        n_ss = int(round(_SS_FRACTION * universe.get_nr_of_atoms()))
        dpd.create_slip_springs(n_ss, 9)
    dpd.config_num_steps_dpd(50)
    dpd.config_num_steps_mc(50)
    dpd.run_simulation(n_steps=_N_STEPS_EQUIL, dt=_DT, with_MC=spec.use_slipsprings)
    n_cov = universe.get_nr_of_bonds()
    b2_meas = float(np.mean(dpd.get_bond_lengths()[:n_cov] ** 2))
    return dpd, b2_meas


def _log_bin(
    t_hold: np.ndarray, values: np.ndarray, t_bin_edges: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    n_bins = len(t_bin_edges) - 1
    binned = np.empty(n_bins, dtype=float)
    centers = np.empty(n_bins, dtype=float)
    for b_idx in range(n_bins):
        if b_idx < n_bins - 1:
            mask = (t_hold >= t_bin_edges[b_idx]) & (t_hold < t_bin_edges[b_idx + 1])
        else:
            mask = (t_hold >= t_bin_edges[b_idx]) & (t_hold <= t_bin_edges[b_idx + 1])
        if np.any(mask):
            binned[b_idx] = float(np.mean(values[mask]))
            centers[b_idx] = float(np.mean(t_hold[mask]))
        else:
            t_mid = 0.5 * (t_bin_edges[b_idx] + t_bin_edges[b_idx + 1])
            nearest = int(np.argmin(np.abs(t_hold - t_mid)))
            binned[b_idx] = float(values[nearest])
            centers[b_idx] = float(t_hold[nearest])
    return centers, binned


def _run_shear_hold(
    dpd: pt.DPDSimulator,
    target_box: pt.Box,
    with_mc: bool,
    t_bin_edges: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Ramp to target_box and record Cauchy stresses (xy, xz, N1 = sxx - syy) over hold."""
    with tempfile.TemporaryDirectory() as tmpdir:
        hold_path = os.path.join(tmpdir, "shear_hold.txt")
        cfg = pt.OutputConfiguration()
        cfg.int_values = [pt.ComputedIntValues.STEP]
        cfg.double_values = [
            pt.ComputedDoubleValues.STRESS_XY,
            pt.ComputedDoubleValues.STRESS_XZ,
            pt.ComputedDoubleValues.STRESS_NXY,
        ]
        cfg.output_every = _OUTPUT_EVERY
        cfg.filename = hold_path

        dpd.config_box_deformation(target_box)
        dpd.run_simulation(n_steps=_N_STEPS_RAMP, dt=_DT, with_MC=with_mc)
        dpd.validate_state()
        dpd.validate_neighbour_list(1.0)

        step_start = dpd.get_current_timestep()
        dpd.config_step_output([cfg])
        dpd.run_simulation(n_steps=_N_STEPS_HOLD, dt=_DT, with_MC=with_mc)
        dpd.config_step_output([])
        data = np.loadtxt(hold_path, skiprows=1)

    t_hold = (data[:, 0] - float(step_start)) * _DT
    # Convert pressure-positive DPD virial stress to Cauchy stress (-sigma_DPD)
    s_xy = -data[:, 1]
    s_xz = -data[:, 2]
    n1 = -data[:, 3]

    t_c, s_xy_bin = _log_bin(t_hold, s_xy, t_bin_edges)
    _, s_xz_bin = _log_bin(t_hold, s_xz, t_bin_edges)
    _, n1_bin = _log_bin(t_hold, n1, t_bin_edges)
    return t_hold, t_c, s_xy_bin, s_xz_bin, n1_bin


def _run_uniaxial_late(
    dpd: pt.DPDSimulator,
    box0: pt.Box,
    with_mc: bool,
) -> float:
    inv_sqrt = 1.0 / np.sqrt(_LAMBDA_UNI)
    target = pt.Box(
        box0.get_low_x() * inv_sqrt,
        box0.get_high_x() * inv_sqrt,
        box0.get_low_y() * inv_sqrt,
        box0.get_high_y() * inv_sqrt,
        box0.get_low_z() * _LAMBDA_UNI,
        box0.get_high_z() * _LAMBDA_UNI,
    )
    strain = _LAMBDA_UNI**2 - 1.0 / _LAMBDA_UNI
    with tempfile.TemporaryDirectory() as tmpdir:
        out_path = os.path.join(tmpdir, "uni_hold.txt")
        cfg = pt.OutputConfiguration()
        cfg.int_values = [pt.ComputedIntValues.STEP]
        cfg.double_values = [
            pt.ComputedDoubleValues.STRESS_XX,
            pt.ComputedDoubleValues.STRESS_YY,
            pt.ComputedDoubleValues.STRESS_ZZ,
        ]
        cfg.output_every = _OUTPUT_EVERY
        cfg.filename = out_path
        dpd.config_box_deformation(target)
        dpd.run_simulation(n_steps=_N_STEPS_RAMP, dt=_DT, with_MC=with_mc)
        step_start = dpd.get_current_timestep()
        dpd.config_step_output([cfg])
        dpd.run_simulation(n_steps=_N_STEPS_HOLD, dt=_DT, with_MC=with_mc)
        dpd.config_step_output([])
        data = np.loadtxt(out_path, skiprows=1)
    t_hold = (data[:, 0] - float(step_start)) * _DT
    sig_true = 0.5 * (data[:, 1] + data[:, 2]) - data[:, 3]
    late = t_hold >= 150.0
    return float(np.mean(sig_true[late] / strain))


def _run_single_task(
    seed: int, spec: _ShearConditionSpec, t_bin_edges: np.ndarray
) -> Dict[str, Any]:
    """Run simple shear, combined triclinic shear, uniaxial, and MEHP checks."""
    universe, vol = _build_network(seed) if spec.is_network else _build_melt(seed)
    box0 = universe.get_box()

    # 1. Simple shear gamma = 1.0 (XY plane)
    dpd_shear, b2_meas = _create_equilibrated_dpd(universe, seed, spec)
    # Evaluate equilibrium MEHP modulus on the equilibrated pre-shear snapshot
    u_eq = dpd_shear.get_universe(with_slipsprings=spec.use_slipsprings)
    mehp = pt.MEHPSimulator(
        u_eq,
        force_evaluator=pt.HookeanForceEvaluator(3.0 / b2_meas),
        is_2d=False,
        crosslinker_type=2,
    )
    mehp.run()
    g_mehp = (_KBT / vol) * float(np.sum(mehp.get_gamma_factors(b2_meas)))

    target_shear = box0.with_simple_shear(_GAMMA_SHEAR, pt.ShearPlane.XY)
    t_hold, t_c, s_xy_bin, _, n1_bin = _run_shear_hold(
        dpd_shear, target_shear, spec.with_mc, t_bin_edges
    )
    g_shear_bin = s_xy_bin / _GAMMA_SHEAR
    late_bin_mask = t_c >= 150.0
    g_shear_late = float(np.mean(g_shear_bin[late_bin_mask]))
    n1_late = float(np.mean(n1_bin[late_bin_mask]))

    # 2. Combined triclinic deformation (XY + XZ shear)
    dpd_tri, _ = _create_equilibrated_dpd(universe, seed, spec)
    f_tri = pt.Box.simple_shear_deformation_gradient(
        _GAMMA_TRI_XY, pt.ShearPlane.XY
    ) @ pt.Box.simple_shear_deformation_gradient(_GAMMA_TRI_XZ, pt.ShearPlane.XZ)
    target_tri = box0.deformed_by(f_tri)
    _, _, tri_xy_bin, tri_xz_bin, _ = _run_shear_hold(
        dpd_tri, target_tri, spec.with_mc, t_bin_edges
    )

    # 3. Uniaxial plateau comparison on networks
    g_uni_late = 0.0
    if spec.is_network:
        dpd_uni, _ = _create_equilibrated_dpd(universe, seed, spec)
        g_uni_late = _run_uniaxial_late(dpd_uni, box0, spec.with_mc)

    return {
        "t_c": t_c,
        "g_shear_bin": g_shear_bin,
        "n1_bin": n1_bin,
        "tri_xy_bin": tri_xy_bin,
        "tri_xz_bin": tri_xz_bin,
        "g_shear_late": g_shear_late,
        "n1_late": n1_late,
        "g_uni_late": g_uni_late,
        "g_mehp": g_mehp,
        "b2_meas": b2_meas,
        "t_hold_end": float(t_hold[-1]),
    }


def run_dpd_shear_study(
    n_seeds: int = _N_SEEDS,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Execute the multi-seed DPD simple shear & triclinic rheology study."""
    workers = resolve_max_workers(max_workers)
    configure_process_threading(workers)
    seeds = [_BASE_SEED + i for i in range(n_seeds)]
    t_bin_edges = np.logspace(np.log10(0.8), np.log10(_N_STEPS_HOLD * _DT), 28)

    tasks: List[Tuple[int, _ShearConditionSpec]] = [
        (seed, spec) for spec in _SPECS for seed in seeds
    ]
    results: Dict[Tuple[int, ShearCondition], Dict[str, Any]] = {}

    if workers > 1:
        with ProcessPoolExecutor(
            max_workers=min(workers, len(tasks)),
            initializer=worker_process_initializer,
        ) as pool:
            fut_map = {
                pool.submit(_run_single_task, seed, spec, t_bin_edges): (
                    seed,
                    spec.condition,
                )
                for seed, spec in tasks
            }
            for fut in as_completed(fut_map):
                results[fut_map[fut]] = fut.result()
    else:
        for seed, spec in tasks:
            results[(seed, spec.condition)] = _run_single_task(seed, spec, t_bin_edges)

    out: Dict[str, Any] = {
        "n_repeats": np.array(n_seeds),
        "gamma_shear": np.array(_GAMMA_SHEAR),
        "gamma_tri_xy": np.array(_GAMMA_TRI_XY),
        "gamma_tri_xz": np.array(_GAMMA_TRI_XZ),
        "t_c": results[(seeds[0], ShearCondition.MELT_NO_SS)]["t_c"],
    }

    for spec in _SPECS:
        cond = spec.condition
        prefix = cond.value
        seed_runs = [results[(s, cond)] for s in seeds]
        for metric in (
            "g_shear_bin",
            "n1_bin",
            "tri_xy_bin",
            "tri_xz_bin",
            "g_shear_late",
            "n1_late",
            "g_uni_late",
            "g_mehp",
        ):
            stacked = np.stack([r[metric] for r in seed_runs], axis=-1)
            stats = compute_ensemble_statistics(stacked, axis=-1)
            out[f"{prefix}_{metric}_mean"] = stats["mean"]
            out[f"{prefix}_{metric}_ci"] = stats["ci"]

    return out
