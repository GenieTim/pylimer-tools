"""
Multi-seed simulation runner for Study: General Triclinic Deformations, Simple Shear,
Poynting Effect, and Material Frame Objectivity.

Evaluates:
1. Volume-preserving uniaxial, equibiaxial, diagonal planar (pure shear), and
   45-degree-rotated planar deformations for Hookean vs. Non-Gaussian networks.
2. Large-strain simple shear (up to gamma = 2.4, crossing gamma = 0.5) including
   shear stress, first/second normal stress differences (N1, N2), and the
   Lodge-Meissner ratio N1 / (gamma * sigma_xy).
3. Entangled networks (EntanglementMode.MERGED_LINKS) under large simple shear
   comparing SlipMode.FIXED vs. SlipMode.SLIDING (SlipLinkRelaxationSolver).
4. Full 6-DOF 3D triclinic Cauchy stress tensor validation against the Neo-Hookean
   prediction and exact SO(3) material frame objectivity checks.

This module is prefixed with an underscore so Sphinx-Gallery ignores it when building
documentation.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
import copy
from enum import Enum
import math
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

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
from pylimer_tools.io.bead_spring_parameter_provider import (  # noqa: E402
    ParameterType,
    get_parameters_for_polymer,
)
import pylimer_tools_cpp as pt  # noqa: E402
from pylimer_tools_cpp import (  # noqa: E402
    EntanglementFilteringMode,
    EntanglementMode,
    HookeanForceEvaluator,
    MCUniverseGenerator,
    MEHPLinearSolverConfig,
    MEHPNonlinearSolverConfig,
    MEHPSimulator,
    MEHPSlipLinkSolverConfig,
    NonlinearSolverAlgorithm,
    NonGaussianSpringForceEvaluator,
    ShearPlane,
    SlipLinkRelaxationMethod,
    SlipMode,
)


class GeneralDeformMode(Enum):
    """Volume-preserving macroscopic deformation protocols."""

    UNIAXIAL = "uniaxial"
    EQUIBIAXIAL = "equibiaxial"
    PLANAR_DIAG = "planar_diag"
    PLANAR_ROT45 = "planar_rot45"


_N_SEEDS: int = 5
_BASE_SEED: int = 20260
_N_STRANDS: int = 1000
_N_BEADS_PER_STRAND: int = 25
_CONVERSION_P: float = 0.96

_STRETCHES: Tuple[float, ...] = (1.1, 1.3, 1.5, 1.8, 2.1, 2.4)
_GAMMAS: Tuple[float, ...] = (0.25, 0.5, 0.8, 1.2, 1.6, 2.0, 2.4)
_ENT_GAMMAS: Tuple[float, ...] = (0.25, 0.5, 1.0, 1.5, 2.0)


def build_deformation_gradient(mode: GeneralDeformMode, lam: float) -> np.ndarray:
    """Return a unimodular 3x3 deformation gradient F for the requested mode."""
    if mode == GeneralDeformMode.UNIAXIAL:
        inv_s = 1.0 / math.sqrt(lam)
        return np.diag([lam, inv_s, inv_s])
    if mode == GeneralDeformMode.EQUIBIAXIAL:
        return np.diag([lam, lam, 1.0 / (lam * lam)])
    if mode == GeneralDeformMode.PLANAR_DIAG:
        return np.diag([lam, 1.0 / lam, 1.0])
    if mode == GeneralDeformMode.PLANAR_ROT45:
        c = math.cos(math.pi / 4.0)
        s = math.sin(math.pi / 4.0)
        r45 = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]], dtype=float)
        return r45 @ np.diag([lam, 1.0 / lam, 1.0]) @ r45.T
    raise ValueError(f"Unsupported GeneralDeformMode: {mode}")


def _build_pdms_kuhn_universe(
    seed: int,
) -> Tuple[pt.Universe, float, float, float, float, float]:
    """Generate a stoichiometric f=4 PDMS Kuhn-scale network."""
    params = get_parameters_for_polymer("PDMS", parameter_type=ParameterType.KUHN)
    l_kuhn = float(params.get("<b>").to("nm").magnitude)
    r02 = float(params.get("<b^2>").to("nm^2").magnitude)
    rho_beads = float(params.get_bead_density())
    gamma_conv = float(params.get_gamma_conversion_factor().to("MPa").magnitude)
    ent_density = float(params.get_entanglement_density())
    sampling_cutoff = float(params.get_sampling_cutoff())

    n_xlinks = _N_STRANDS // 2
    box_l = ((_N_STRANDS * _N_BEADS_PER_STRAND + n_xlinks) / rho_beads) ** (1.0 / 3.0)

    gen = MCUniverseGenerator(box_l, box_l, box_l)
    gen.set_seed(int(seed))
    gen.config_nr_of_mc_steps(0)
    gen.set_bead_distance(l_kuhn)
    gen.set_mean_squared_bead_distance(r02, update_mean=False)
    gen.add_crosslinkers(n_xlinks, 4, 2)
    gen.add_strands(_N_STRANDS, [_N_BEADS_PER_STRAND] * _N_STRANDS, 1)
    gen.link_strands_to_conversion(_CONVERSION_P)
    universe = gen.get_universe()
    return universe, l_kuhn, r02, gamma_conv, ent_density, sampling_cutoff


def _make_nl_config() -> MEHPNonlinearSolverConfig:
    cfg = MEHPNonlinearSolverConfig()
    cfg.algorithm = NonlinearSolverAlgorithm.LD_LBFGS
    cfg.xtol = 1e-12
    cfg.ftol = 1e-10
    cfg.max_nr_of_steps = 20000
    return cfg


def _extract_reduced_stress(
    mode: GeneralDeformMode,
    lam: float,
    stress_mpa: np.ndarray,
) -> float:
    """Compute Mooney-Rivlin reduced stress f* [MPa] for the deformation mode."""
    if mode == GeneralDeformMode.UNIAXIAL:
        sig_eng = (stress_mpa[0, 0] - 0.5 * (stress_mpa[1, 1] + stress_mpa[2, 2])) / lam
        return sig_eng / (lam - 1.0 / (lam * lam))
    if mode == GeneralDeformMode.EQUIBIAXIAL:
        sig_eng = (0.5 * (stress_mpa[0, 0] + stress_mpa[1, 1]) - stress_mpa[2, 2]) / lam
        return sig_eng / (lam - 1.0 / (lam**5))
    if mode == GeneralDeformMode.PLANAR_DIAG:
        sig_eng = (stress_mpa[0, 0] - stress_mpa[1, 1]) / lam
        return sig_eng / (lam - 1.0 / (lam**3))
    if mode == GeneralDeformMode.PLANAR_ROT45:
        e1 = np.array([1.0, 1.0, 0.0], dtype=float) / math.sqrt(2.0)
        e2 = np.array([-1.0, 1.0, 0.0], dtype=float) / math.sqrt(2.0)
        s11 = float(e1 @ stress_mpa @ e1)
        s22 = float(e2 @ stress_mpa @ e2)
        sig_eng = (s11 - s22) / lam
        return sig_eng / (lam - 1.0 / (lam**3))
    raise ValueError(f"Unsupported GeneralDeformMode: {mode}")


def _run_single_seed(seed: int) -> Dict[str, Any]:
    """Run all general deformation sub-studies for one network realization."""
    universe, l_kuhn, r02, gamma_conv, ent_density, sampling_cutoff = (
        _build_pdms_kuhn_universe(seed)
    )
    vol = universe.get_volume()
    box0 = universe.get_box()

    hookean_eval = HookeanForceEvaluator(3.0 / (l_kuhn * l_kuhn))
    nongauss_eval = NonGaussianSpringForceEvaluator(1.0, l_kuhn)
    lin_cfg = MEHPLinearSolverConfig()
    nl_cfg = _make_nl_config()

    # Phantom network equilibration (Hookean and Non-Gaussian share same zero-stress ref)
    sim_hook_eq = MEHPSimulator(
        universe,
        force_evaluator=hookean_eval,
        is_2d=False,
        crosslinker_type=2,
    )
    sim_hook_eq.run(lin_cfg)
    g_phantom = gamma_conv * float(np.sum(sim_hook_eq.get_gamma_factors(r02))) / vol
    stress_eq_hook = (
        np.asarray(sim_hook_eq.get_stress_tensor(), dtype=float) * gamma_conv
    )

    sim_ng_eq = MEHPSimulator(
        universe,
        force_evaluator=nongauss_eval,
        is_2d=False,
        crosslinker_type=2,
    )
    sim_ng_eq.run(nl_cfg)
    stress_eq_ng = np.asarray(sim_ng_eq.get_stress_tensor(), dtype=float) * gamma_conv

    # 1. Multi-mode Mooney-Rivlin reduced stress f*(lam)
    modes = (
        GeneralDeformMode.UNIAXIAL,
        GeneralDeformMode.EQUIBIAXIAL,
        GeneralDeformMode.PLANAR_DIAG,
        GeneralDeformMode.PLANAR_ROT45,
    )
    fstar_hook = np.zeros((len(modes), len(_STRETCHES)), dtype=float)
    fstar_ng = np.zeros((len(modes), len(_STRETCHES)), dtype=float)

    for m_idx, mode in enumerate(modes):
        for l_idx, lam in enumerate(_STRETCHES):
            f_mat = build_deformation_gradient(mode, lam)
            target_box = box0.deformed_by(f_mat)

            s_h = copy.copy(sim_hook_eq)
            s_h.deform_to(target_box)
            s_h.run(lin_cfg)
            st_h = (
                np.asarray(s_h.get_stress_tensor(), dtype=float) * gamma_conv
                - stress_eq_hook
            )
            fstar_hook[m_idx, l_idx] = _extract_reduced_stress(mode, lam, st_h)

            s_ng = copy.copy(sim_ng_eq)
            s_ng.deform_to(target_box)
            s_ng.run(nl_cfg)
            st_ng = (
                np.asarray(s_ng.get_stress_tensor(), dtype=float) * gamma_conv
                - stress_eq_ng
            )
            fstar_ng[m_idx, l_idx] = _extract_reduced_stress(mode, lam, st_ng)

    # 2. Simple shear: shear stress, N1, N2, and Lodge-Meissner ratio
    # Use +/-gamma symmetrization to eliminate finite-size equilibrium anisotropy
    # and the 2*gamma*sigma_xy,0 cross-term in N1.
    shear_xy_hook = np.zeros(len(_GAMMAS), dtype=float)
    shear_n1_hook = np.zeros(len(_GAMMAS), dtype=float)
    shear_n2_hook = np.zeros(len(_GAMMAS), dtype=float)
    shear_xy_ng = np.zeros(len(_GAMMAS), dtype=float)
    shear_n1_ng = np.zeros(len(_GAMMAS), dtype=float)
    shear_n2_ng = np.zeros(len(_GAMMAS), dtype=float)

    n1_0_hook = stress_eq_hook[0, 0] - stress_eq_hook[1, 1]
    n2_0_hook = stress_eq_hook[1, 1] - stress_eq_hook[2, 2]
    n1_0_ng = stress_eq_ng[0, 0] - stress_eq_ng[1, 1]
    n2_0_ng = stress_eq_ng[1, 1] - stress_eq_ng[2, 2]

    for g_idx, gamma in enumerate(_GAMMAS):
        s_box_pos = box0.with_simple_shear(gamma, ShearPlane.XY)
        s_box_neg = box0.with_simple_shear(-gamma, ShearPlane.XY)

        s_h_pos = copy.copy(sim_hook_eq)
        s_h_pos.deform_to(s_box_pos)
        s_h_pos.run(lin_cfg)
        st_h_pos = np.asarray(s_h_pos.get_stress_tensor(), dtype=float) * gamma_conv

        s_h_neg = copy.copy(sim_hook_eq)
        s_h_neg.deform_to(s_box_neg)
        s_h_neg.run(lin_cfg)
        st_h_neg = np.asarray(s_h_neg.get_stress_tensor(), dtype=float) * gamma_conv

        shear_xy_hook[g_idx] = 0.5 * (st_h_pos[0, 1] - st_h_neg[0, 1])
        shear_n1_hook[g_idx] = (
            0.5
            * ((st_h_pos[0, 0] - st_h_pos[1, 1]) + (st_h_neg[0, 0] - st_h_neg[1, 1]))
            - n1_0_hook
        )
        shear_n2_hook[g_idx] = (
            0.5
            * ((st_h_pos[1, 1] - st_h_pos[2, 2]) + (st_h_neg[1, 1] - st_h_neg[2, 2]))
            - n2_0_hook
        )

        s_ng_pos = copy.copy(sim_ng_eq)
        s_ng_pos.deform_to(s_box_pos)
        s_ng_pos.run(nl_cfg)
        st_ng_pos = np.asarray(s_ng_pos.get_stress_tensor(), dtype=float) * gamma_conv

        s_ng_neg = copy.copy(sim_ng_eq)
        s_ng_neg.deform_to(s_box_neg)
        s_ng_neg.run(nl_cfg)
        st_ng_neg = np.asarray(s_ng_neg.get_stress_tensor(), dtype=float) * gamma_conv

        shear_xy_ng[g_idx] = 0.5 * (st_ng_pos[0, 1] - st_ng_neg[0, 1])
        shear_n1_ng[g_idx] = (
            0.5
            * (
                (st_ng_pos[0, 0] - st_ng_pos[1, 1])
                + (st_ng_neg[0, 0] - st_ng_neg[1, 1])
            )
            - n1_0_ng
        )
        shear_n2_ng[g_idx] = (
            0.5
            * (
                (st_ng_pos[1, 1] - st_ng_pos[2, 2])
                + (st_ng_neg[1, 1] - st_ng_neg[2, 2])
            )
            - n2_0_ng
        )

    # 3. Entangled MERGED_LINKS: SlipMode.FIXED vs SlipMode.SLIDING under simple shear
    n_ent = int(round(ent_density * vol))
    sim_ent_base = MEHPSimulator.construct_with_random_entanglements(
        universe,
        nr_of_entanglements_to_sample=n_ent,
        upper_sampling_cutoff=sampling_cutoff,
        same_strand_cutoff=3.0,
        entanglement_mode=EntanglementMode.MERGED_LINKS,
        crosslinker_type=2,
        seed=f"ent_shear_{seed}",
        filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
    )
    sim_ent_fixed_eq = MEHPSimulator(
        sim_ent_base.get_network(), hookean_eval, is_2d=False
    )
    sim_ent_fixed_eq.run(lin_cfg)
    g_ent_fixed = (
        gamma_conv * float(np.sum(sim_ent_fixed_eq.get_gamma_factors(r02))) / vol
    )
    stress_eq_ent_fixed = (
        np.asarray(sim_ent_fixed_eq.get_stress_tensor(), dtype=float) * gamma_conv
    )
    n1_0_ent_fixed = stress_eq_ent_fixed[0, 0] - stress_eq_ent_fixed[1, 1]

    slip_cfg = MEHPSlipLinkSolverConfig()
    slip_cfg.slip_mode = SlipMode.SLIDING
    slip_cfg.method = SlipLinkRelaxationMethod.ANDERSON_ACCELERATED
    slip_cfg.max_nr_of_steps = 100000
    slip_cfg.xtol = 1e-7
    sim_ent_slide_eq = MEHPSimulator(
        sim_ent_base.get_network(), hookean_eval, is_2d=False
    )
    sim_ent_slide_eq.run(slip_cfg)
    g_ent_slide = (
        gamma_conv * float(np.sum(sim_ent_slide_eq.get_gamma_factors(r02))) / vol
    )
    stress_eq_ent_slide = (
        np.asarray(sim_ent_slide_eq.get_stress_tensor(), dtype=float) * gamma_conv
    )
    n1_0_ent_slide = stress_eq_ent_slide[0, 0] - stress_eq_ent_slide[1, 1]

    ent_fixed_xy = np.zeros(len(_ENT_GAMMAS), dtype=float)
    ent_fixed_n1 = np.zeros(len(_ENT_GAMMAS), dtype=float)
    ent_slide_xy = np.zeros(len(_ENT_GAMMAS), dtype=float)
    ent_slide_n1 = np.zeros(len(_ENT_GAMMAS), dtype=float)

    for g_idx, gamma in enumerate(_ENT_GAMMAS):
        s_box_pos = box0.with_simple_shear(gamma, ShearPlane.XY)
        s_box_neg = box0.with_simple_shear(-gamma, ShearPlane.XY)

        sf_pos = copy.copy(sim_ent_fixed_eq)
        sf_pos.deform_to(s_box_pos)
        sf_pos.run(lin_cfg)
        st_f_pos = np.asarray(sf_pos.get_stress_tensor(), dtype=float) * gamma_conv

        sf_neg = copy.copy(sim_ent_fixed_eq)
        sf_neg.deform_to(s_box_neg)
        sf_neg.run(lin_cfg)
        st_f_neg = np.asarray(sf_neg.get_stress_tensor(), dtype=float) * gamma_conv

        ent_fixed_xy[g_idx] = 0.5 * (st_f_pos[0, 1] - st_f_neg[0, 1])
        ent_fixed_n1[g_idx] = (
            0.5
            * ((st_f_pos[0, 0] - st_f_pos[1, 1]) + (st_f_neg[0, 0] - st_f_neg[1, 1]))
            - n1_0_ent_fixed
        )

        ss_pos = copy.copy(sim_ent_slide_eq)
        ss_pos.deform_to(s_box_pos)
        ss_pos.run(slip_cfg)
        st_s_pos = np.asarray(ss_pos.get_stress_tensor(), dtype=float) * gamma_conv

        ss_neg = copy.copy(sim_ent_slide_eq)
        ss_neg.deform_to(s_box_neg)
        ss_neg.run(slip_cfg)
        st_s_neg = np.asarray(ss_neg.get_stress_tensor(), dtype=float) * gamma_conv

        ent_slide_xy[g_idx] = 0.5 * (st_s_pos[0, 1] - st_s_neg[0, 1])
        ent_slide_n1[g_idx] = (
            0.5
            * ((st_s_pos[0, 0] - st_s_pos[1, 1]) + (st_s_neg[0, 0] - st_s_neg[1, 1]))
            - n1_0_ent_slide
        )

    # 4. General 6-DOF 3D triclinic deformation & SO(3) objectivity
    f_tri = np.array(
        [
            [1.22, 0.45, -0.30],
            [0.08, 0.90, 0.25],
            [-0.12, 0.14, 1.0],
        ],
        dtype=float,
    )
    f_tri /= np.linalg.det(f_tri) ** (1.0 / 3.0)
    tri_box = box0.deformed_by(f_tri)

    s_tri_h = copy.copy(sim_hook_eq)
    s_tri_h.deform_to(tri_box)
    s_tri_h.run(lin_cfg)
    st_tri_h = np.asarray(s_tri_h.get_stress_tensor(), dtype=float) * gamma_conv

    s_tri_ng = copy.copy(sim_ng_eq)
    s_tri_ng.deform_to(tri_box)
    s_tri_ng.run(nl_cfg)
    st_tri_ng = np.asarray(s_tri_ng.get_stress_tensor(), dtype=float) * gamma_conv

    axis = np.array([1.0, -2.0, 1.5], dtype=float)
    axis /= np.linalg.norm(axis)
    theta = 0.85
    k_mat = np.array(
        [
            [0.0, -axis[2], axis[1]],
            [axis[2], 0.0, -axis[0]],
            [-axis[1], axis[0], 0.0],
        ],
        dtype=float,
    )
    q_rot = (
        np.eye(3) + math.sin(theta) * k_mat + (1.0 - math.cos(theta)) * (k_mat @ k_mat)
    )
    rot_tri_box = box0.deformed_by(q_rot @ f_tri)
    s_rot_h = copy.copy(sim_hook_eq)
    s_rot_h.deform_to(rot_tri_box)
    s_rot_h.run(lin_cfg)
    st_rot_h = np.asarray(s_rot_h.get_stress_tensor(), dtype=float) * gamma_conv
    obj_err = float(np.linalg.norm(st_rot_h - (q_rot @ st_tri_h @ q_rot.T), ord="fro"))

    # Voigt 6-component excess stress relative to equilibrium isotropic pressure
    # sigma_excess = sigma(F) - (tr(stress_eq) / 3) * I
    p_eq_hook = float(np.trace(stress_eq_hook)) / 3.0
    nh_excess = g_phantom * (f_tri @ f_tri.T - np.eye(3))
    hook_excess = st_tri_h - p_eq_hook * np.eye(3)
    p_eq_ng = float(np.trace(stress_eq_ng)) / 3.0
    ng_excess = st_tri_ng - p_eq_ng * np.eye(3)

    voigt_idx = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
    tri_voigt_nh = np.array([nh_excess[i, j] for i, j in voigt_idx], dtype=float)
    tri_voigt_hook = np.array([hook_excess[i, j] for i, j in voigt_idx], dtype=float)
    tri_voigt_ng = np.array([ng_excess[i, j] for i, j in voigt_idx], dtype=float)

    return {
        "g_phantom": g_phantom,
        "g_ent_fixed": g_ent_fixed,
        "g_ent_slide": g_ent_slide,
        "fstar_hook": fstar_hook,
        "fstar_ng": fstar_ng,
        "shear_xy_hook": shear_xy_hook,
        "shear_n1_hook": shear_n1_hook,
        "shear_n2_hook": shear_n2_hook,
        "shear_xy_ng": shear_xy_ng,
        "shear_n1_ng": shear_n1_ng,
        "shear_n2_ng": shear_n2_ng,
        "ent_fixed_xy": ent_fixed_xy,
        "ent_fixed_n1": ent_fixed_n1,
        "ent_slide_xy": ent_slide_xy,
        "ent_slide_n1": ent_slide_n1,
        "tri_voigt_nh": tri_voigt_nh,
        "tri_voigt_hook": tri_voigt_hook,
        "tri_voigt_ng": tri_voigt_ng,
        "objectivity_err": obj_err,
    }


def _pack_stats(
    out: Dict[str, Any], prefix: str, arr: np.ndarray, axis: int = -1
) -> None:
    stats = compute_ensemble_statistics(arr, axis=axis)
    out[f"{prefix}_mean"] = stats["mean"]
    out[f"{prefix}_ci"] = stats["ci"]


def run_general_deformation_study(
    n_seeds: int = _N_SEEDS,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Run the multi-seed general triclinic deformation ensemble study."""
    workers = resolve_max_workers(max_workers)
    configure_process_threading(workers)
    seeds: Sequence[int] = [_BASE_SEED + i for i in range(n_seeds)]

    per_seed: List[Optional[Dict[str, Any]]] = [None] * n_seeds
    if workers > 1 and n_seeds > 1:
        with ProcessPoolExecutor(
            max_workers=min(workers, n_seeds),
            initializer=worker_process_initializer,
        ) as pool:
            fut_to_idx = {
                pool.submit(_run_single_seed, s): idx for idx, s in enumerate(seeds)
            }
            for fut in as_completed(fut_to_idx):
                per_seed[fut_to_idx[fut]] = fut.result()
    else:
        for idx, s in enumerate(seeds):
            per_seed[idx] = _run_single_seed(s)

    seed_dicts: List[Dict[str, Any]] = [d for d in per_seed if d is not None]

    out: Dict[str, Any] = {
        "n_repeats": np.array(n_seeds),
        "stretches": np.array(_STRETCHES, dtype=float),
        "gammas": np.array(_GAMMAS, dtype=float),
        "ent_gammas": np.array(_ENT_GAMMAS, dtype=float),
        "mode_names": np.array(
            [
                m.value
                for m in (
                    GeneralDeformMode.UNIAXIAL,
                    GeneralDeformMode.EQUIBIAXIAL,
                    GeneralDeformMode.PLANAR_DIAG,
                    GeneralDeformMode.PLANAR_ROT45,
                )
            ]
        ),
        "voigt_labels": np.array(["xx", "yy", "zz", "xy", "xz", "yz"]),
        "max_objectivity_err": np.array(
            max(d["objectivity_err"] for d in seed_dicts), dtype=float
        ),
    }

    for key in (
        "g_phantom",
        "g_ent_fixed",
        "g_ent_slide",
        "fstar_hook",
        "fstar_ng",
        "shear_xy_hook",
        "shear_n1_hook",
        "shear_n2_hook",
        "shear_xy_ng",
        "shear_n1_ng",
        "shear_n2_ng",
        "ent_fixed_xy",
        "ent_fixed_n1",
        "ent_slide_xy",
        "ent_slide_n1",
        "tri_voigt_nh",
        "tri_voigt_hook",
        "tri_voigt_ng",
    ):
        stacked = np.stack([d[key] for d in seed_dicts], axis=-1)
        _pack_stats(out, key, stacked, axis=-1)

    # Also compute Lodge-Meissner ratio per seed before aggregating
    gammas_arr = np.array(_GAMMAS, dtype=float)
    ent_gammas_arr = np.array(_ENT_GAMMAS, dtype=float)
    lm_hook = np.stack(
        [d["shear_n1_hook"] / (gammas_arr * d["shear_xy_hook"]) for d in seed_dicts],
        axis=-1,
    )
    lm_ng = np.stack(
        [d["shear_n1_ng"] / (gammas_arr * d["shear_xy_ng"]) for d in seed_dicts],
        axis=-1,
    )
    lm_ent_fixed = np.stack(
        [d["ent_fixed_n1"] / (ent_gammas_arr * d["ent_fixed_xy"]) for d in seed_dicts],
        axis=-1,
    )
    lm_ent_slide = np.stack(
        [d["ent_slide_n1"] / (ent_gammas_arr * d["ent_slide_xy"]) for d in seed_dicts],
        axis=-1,
    )
    _pack_stats(out, "lm_hook", lm_hook, axis=-1)
    _pack_stats(out, "lm_ng", lm_ng, axis=-1)
    _pack_stats(out, "lm_ent_fixed", lm_ent_fixed, axis=-1)
    _pack_stats(out, "lm_ent_slide", lm_ent_slide, axis=-1)

    return out
