"""
Simulation runners for the Topology, Normal Mode Eigenvalues & Viscoelasticity study.

Provides parallelized, cache-friendly study functions investigating:
  1. **Controlled Factor Ablation & Sensitivity Analysis**: Quantifying the approximate
     effects of entanglements (phantom, half, reference, 1.5x, sliding slip-links),
     intramolecular loops (primary and secondary loop suppression), dangling and free
     chains (conversion, stoichiometry, explicit monofunctional strands), and
     strand-length distribution (mean N and polydispersity) on G_eq (MEHP),
     G'(omega), and G''(omega) (exact NMA).
  2. **Ensemble Topology-Eigenvalue-Viscoelasticity Correlation**: Computing exact
     Laplacian spectra, MEHP G_eq, and topological descriptors (loop fractions,
     dangling/free/active fractions, entanglement density, strand-length moments,
     cycle rank, effective functionality, and resistance distance) across a diverse
     stratified ensemble of PDMS networks to correlate eigenvalues with topology.
  3. **Mode-Resolved Eigenvector Participation**: Projecting exact eigenvectors onto
     topological atom classes (active backbone, dangling chains, primary loops,
     free/soluble chains, and entangled beads) across the eigenvalue spectrum.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from enum import Enum
import math
from pathlib import Path
import sys
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr

_EXAMPLES_DIR = str(Path(__file__).resolve().parents[1])
if _EXAMPLES_DIR not in sys.path:
    sys.path.insert(0, _EXAMPLES_DIR)

from _example_cache import (  # noqa: E402
    compute_ensemble_statistics,
    configure_process_threading,
    resolve_max_workers,
    worker_process_initializer,
)
from pylimer_tools.calc.structure_analysis import (  # noqa: E402
    compute_effective_crosslinker_functionalities,
)
from pylimer_tools.io.bead_spring_parameter_provider import (  # noqa: E402
    ParameterType,
    Parameters,
    get_parameters_for_polymer,
)
import pylimer_tools_cpp as pt  # noqa: E402


class FactorCase(Enum):
    """Controlled factor ablation / perturbation cases around a PDMS baseline."""

    BASELINE = "baseline"
    NO_ENTANGLEMENTS = "no_entanglements"
    HALF_ENTANGLEMENTS = "half_entanglements"
    HIGH_ENTANGLEMENTS = "high_entanglements"
    NO_PRIMARY_LOOPS = "no_primary_loops"
    NO_PRIM_SEC_LOOPS = "no_prim_sec_loops"
    HIGH_CONVERSION = "high_conversion"
    LOW_CONVERSION = "low_conversion"
    OFF_STOICH_LOW_R = "off_stoich_low_r"
    OFF_STOICH_HIGH_R = "off_stoich_high_r"
    MONOFUNC_DANGLING = "monofunc_dangling"
    SHORT_STRANDS = "short_strands"
    LONG_STRANDS = "long_strands"
    POLYDISPERSE = "polydisperse"


FACTOR_CASE_ORDER: Tuple[FactorCase, ...] = tuple(FactorCase)


@dataclass(frozen=True)
class PdmsParams:
    """Extracted Gaussian PDMS coarse-grained parameters."""

    b: float
    b2: float
    r02: float
    cutoff: float
    ent_density: float
    bead_density: float
    gamma_conv: float


@dataclass(frozen=True)
class NetworkSpec:
    """Specification for generating a single PDMS network realization."""

    box_l: float
    mean_n: int
    conversion: float
    stoichiometry: float
    ent_scale: float
    p_primary_loop: float
    p_secondary_loop: float
    dispersity: float
    monofunc_frac: float
    seed: int


def _load_pdms_params() -> PdmsParams:
    """Load PDMS ParameterType.GAUSSIAN unit-consistent parameters."""
    params = get_parameters_for_polymer("PDMS", parameter_type=ParameterType.GAUSSIAN)
    assert isinstance(params, Parameters)
    dist_unit = params.get("distance_units")
    return PdmsParams(
        b=float(params.get("<b>").to(dist_unit).magnitude),
        b2=float(params.get("<b^2>").to(dist_unit**2).magnitude),
        r02=float(params.get("R02").to(dist_unit**2).magnitude),
        cutoff=float(params.get_sampling_cutoff()),
        ent_density=float(params.get_entanglement_density()),
        bead_density=float(params.get_bead_density()),
        gamma_conv=float(params.get_gamma_conversion_factor().to("MPa").magnitude),
    )


def _sample_strand_lengths(
    n_strands: int,
    mean_n: int,
    dispersity: float,
    rng: np.random.Generator,
) -> List[int]:
    """Generate integer strand lengths with target mean and dispersity D = <N^2>/<N>^2."""
    if n_strands <= 0:
        return []
    if dispersity <= 1.0 + 1e-6:
        return [int(mean_n)] * n_strands
    sigma2 = math.log(float(dispersity))
    sigma = math.sqrt(max(sigma2, 1e-12))
    mu = math.log(float(mean_n)) - 0.5 * sigma2
    raw = rng.lognormal(mean=mu, sigma=sigma, size=n_strands)
    lengths = np.maximum(4, np.rint(raw).astype(int))
    return [int(x) for x in lengths]


def _build_network(
    spec: NetworkSpec,
    pdms: PdmsParams,
) -> Tuple[pt.MCUniverseGenerator, pt.StrandPairEntanglements, List[int], float]:
    """Build a PDMS network with MCUniverseGenerator and sample entanglements."""
    vol = float(spec.box_l) ** 3
    rng = np.random.default_rng(int(spec.seed) + 7919)

    n_total_strands = max(
        6,
        int(round(pdms.bead_density * vol / (spec.mean_n + 0.5 * spec.stoichiometry))),
    )
    n_mono = int(round(spec.monofunc_frac * n_total_strands))
    n_bifunc = max(4, n_total_strands - n_mono)

    # Reactive chain ends: 2 per bifunctional strand + 1 per monofunctional strand
    total_chain_ends = 2 * n_bifunc + n_mono
    n_xlinks = max(2, int(round(0.25 * spec.stoichiometry * total_chain_ends)))
    max_reachable_p = float(total_chain_ends) / float(4 * n_xlinks)
    effective_p = min(float(spec.conversion), max_reachable_p * 0.999)

    bifunc_lengths = _sample_strand_lengths(n_bifunc, spec.mean_n, spec.dispersity, rng)
    mono_lengths = _sample_strand_lengths(n_mono, spec.mean_n, spec.dispersity, rng)
    all_lengths = bifunc_lengths + mono_lengths

    gen = pt.MCUniverseGenerator(spec.box_l, spec.box_l, spec.box_l)
    gen.set_seed(int(spec.seed))
    gen.config_nr_of_mc_steps(0)
    gen.set_bead_distance(pdms.b)
    gen.set_mean_squared_bead_distance(pdms.b2)
    gen.config_primary_loop_probability(float(spec.p_primary_loop))
    gen.config_secondary_loop_probability(float(spec.p_secondary_loop))

    gen.add_strands(n_bifunc, bifunc_lengths, strand_atom_type=1)
    if n_mono > 0:
        gen.add_monofunctional_strands(
            n_mono, mono_lengths, monofunctional_strand_atom_type=4
        )
    gen.add_crosslinkers(n_xlinks, 4)
    gen.link_strands_to_conversion(effective_p)

    n_ent_target = int(round(spec.ent_scale * pdms.ent_density * vol))
    if n_ent_target > 0:
        es = gen.sample_entanglements(
            nr_of_entanglements_to_sample=n_ent_target,
            upper_cutoff=pdms.cutoff,
            seed=f"ent_{spec.seed}",
            filtering_mode=pt.EntanglementFilteringMode.OMIT_INACTIVE,
        )
    else:
        es = pt.StrandPairEntanglements()

    return gen, es, all_lengths, vol


def _compute_secondary_loop_fraction(cu: pt.CrosslinkerUniverse) -> float:
    """Compute fraction of strands participating in secondary loops (parallel edges between two distinct crosslinkers)."""
    s_from = cu.strand_from
    s_to = cu.strand_to
    n_strands = len(s_from)
    if n_strands == 0:
        return 0.0
    pair_counts: Dict[Tuple[int, int], int] = {}
    for u, v in zip(s_from, s_to):
        if u >= 0 and v >= 0 and u != v:
            key = (u, v) if u < v else (v, u)
            pair_counts[key] = pair_counts.get(key, 0) + 1
    n_sec_strands = sum(cnt for cnt in pair_counts.values() if cnt >= 2)
    return float(n_sec_strands) / float(n_strands)


def _compute_xlink_mean_resistance(cu: pt.CrosslinkerUniverse) -> float:
    """Compute mean pairwise effective resistance on the largest connected component of the crosslinker graph."""
    s_from = cu.strand_from
    s_to = cu.strand_to
    beads = cu.beads_in_strand
    n_xl = len(cu.strands_of_xlink)
    if n_xl < 2:
        return float("nan")

    edge_u: List[int] = []
    edge_v: List[int] = []
    edge_w: List[float] = []
    for u, v, n_b in zip(s_from, s_to, beads):
        if u >= 0 and v >= 0 and u != v:
            edge_u.append(int(u))
            edge_v.append(int(v))
            edge_w.append(1.0 / float(max(1, n_b + 1)))

    if not edge_u:
        return float("nan")

    rda = pt.ResistanceDistanceAnalysis(edge_u, edge_v, edge_w, n_xl)
    comps = rda.get_connected_components()
    if not comps:
        return float("nan")
    largest = max(comps, key=len)
    n_lcc = len(largest)
    if n_lcc < 2:
        return float("nan")

    # Build sub-graph on largest connected component
    local_map = {node: idx for idx, node in enumerate(largest)}
    sub_u: List[int] = []
    sub_v: List[int] = []
    sub_w: List[float] = []
    for u, v, w in zip(edge_u, edge_v, edge_w):
        if u in local_map and v in local_map:
            sub_u.append(local_map[u])
            sub_v.append(local_map[v])
            sub_w.append(w)

    rda_lcc = pt.ResistanceDistanceAnalysis(sub_u, sub_v, sub_w, n_lcc)
    kirchhoff = float(rda_lcc.compute_kirchhoff_index())
    # Mean pairwise effective resistance = 2 * K(G) / (N * (N - 1))
    return (2.0 * kirchhoff) / float(n_lcc * (n_lcc - 1))


def _classify_atoms_topologically(
    univ: pt.Universe,
    crosslinker_type: int = 2,
) -> np.ndarray:
    """Classify every atom (by 0-based vertex index) into mutually exclusive topological classes:
    0 = active backbone (2-core, excluding primary-loop interior beads)
    1 = primary loop interior beads (attached to the 2-core)
    2 = dangling chains & branches (inactive atoms connected to a 2-core)
    3 = free / soluble clusters (connected components containing no 2-core)
    """
    n_atoms = univ.get_nr_of_atoms()
    if n_atoms == 0:
        return np.zeros(0, dtype=int)

    active_mask = np.asarray(univ.identify_active_atoms(crosslinker_type), dtype=bool)
    edges = univ.get_edges()
    nma_chem = pt.NormalModeAnalyzer(
        edges["edge_from"], edges["edge_to"], num_nodes=n_atoms
    )
    n_comp, comp_labels = connected_components(nma_chem.matrix, directed=False)

    comp_has_active = np.zeros(n_comp, dtype=bool)
    if np.any(active_mask):
        comp_has_active[comp_labels[active_mask]] = True

    atom_class = np.full(n_atoms, 3, dtype=int)  # default: free / soluble
    atom_class[comp_has_active[comp_labels]] = (
        2  # inactive on a 2-core component = dangling
    )
    atom_class[active_mask] = 0  # active 2-core backbone

    # Mark primary loop interior beads
    atoms = univ.get_atoms()
    id_to_vidx = {a.get_id(): i for i, a in enumerate(atoms)}
    chains = univ.get_chains_with_crosslinker(crosslinker_type=crosslinker_type)
    for ch in chains:
        if ch.get_strand_type() == pt.MoleculeType.PRIMARY_LOOP:
            for a in ch.get_atoms():
                if a.get_type() != crosslinker_type:
                    vidx = id_to_vidx[a.get_id()]
                    if atom_class[vidx] == 0:
                        atom_class[vidx] = 1
    return atom_class


def _evaluate_single_network(
    spec: NetworkSpec,
    pdms: PdmsParams,
    freqs: np.ndarray,
    compute_sliding_mehp: bool = False,
) -> Dict[str, Any]:
    """Generate one PDMS network and compute topology, MEHP G_eq, and exact NMA spectrum."""
    gen, es, strand_lengths, vol = _build_network(spec, pdms)
    scale = pdms.gamma_conv / vol
    cu = gen.get_crosslinker_universe()
    n_strands = len(cu.strand_from)

    # Strand categories
    cats = [cu.classify_strand(i) for i in range(n_strands)]
    f_prim_loop = float(cats.count(pt.StrandCategory.PRIMARY_LOOP)) / float(
        max(1, n_strands)
    )
    f_sec_loop = _compute_secondary_loop_fraction(cu)

    # Strand-length moments
    len_arr = np.asarray(strand_lengths, dtype=float)
    mean_n_actual = float(np.mean(len_arr)) if len_arr.size > 0 else 0.0
    dispersity_actual = (
        float(np.mean(len_arr**2) / (mean_n_actual**2)) if mean_n_actual > 0 else 1.0
    )

    # MEHP equilibrium shear modulus (fixed merged links or phantom)
    ent_mode = (
        pt.EntanglementMode.MERGED_LINKS if len(es) > 0 else pt.EntanglementMode.NONE
    )
    fb = gen.get_mehp_simulator(es, entanglement_mode=ent_mode)
    fb.run()
    g_eq = float(scale * np.sum(fb.get_gamma_factors(pdms.r02)))

    g_eq_sliding = g_eq
    if compute_sliding_mehp and len(es) > 0:
        fb_slide = gen.get_mehp_simulator(
            es, entanglement_mode=pt.EntanglementMode.MERGED_LINKS
        )
        cfg_slide = pt.MEHPSlipLinkSolverConfig()
        cfg_slide.slip_mode = pt.SlipMode.SLIDING
        cfg_slide.method = pt.SlipLinkRelaxationMethod.ANDERSON_ACCELERATED
        cfg_slide.max_nr_of_steps = 100000
        cfg_slide.xtol = 1e-7
        fb_slide.run(cfg_slide)
        g_eq_sliding = float(scale * np.sum(fb_slide.get_gamma_factors(pdms.r02)))

    # Chemical universe topology (before adding entanglement bonds)
    univ_chem = gen.get_universe()
    n_atoms = univ_chem.get_nr_of_atoms()
    atom_class = _classify_atoms_topologically(univ_chem, crosslinker_type=2)
    f_active = (
        float(np.mean((atom_class == 0) | (atom_class == 1))) if n_atoms > 0 else 0.0
    )
    f_dangle = float(np.mean(atom_class == 2)) if n_atoms > 0 else 0.0
    f_free = float(np.mean(atom_class == 3)) if n_atoms > 0 else 0.0

    xl_funcs = compute_effective_crosslinker_functionalities(
        univ_chem, crosslinker_type=2
    )
    mean_f_eff = float(np.mean(xl_funcs)) if xl_funcs else 0.0

    # Cycle rank density on chemical bond graph: xi = E - V + C
    chem_edges = univ_chem.get_edges()
    n_chem_edges = len(chem_edges["edge_from"])
    n_chem_clusters = len(univ_chem.get_clusters())
    cycle_rank_density = float(n_chem_edges - n_atoms + n_chem_clusters) / vol

    # Crosslinker-graph mean effective resistance
    mean_res = _compute_xlink_mean_resistance(cu)

    # Add sampled entanglement bonds for NMA
    atom_pairs = es.to_atom_pair_entanglements(cu)
    pairs = atom_pairs.pairs_of_atoms
    n_ent = len(pairs)
    ent_density_actual = float(n_ent) / vol

    if pairs:
        univ_chem.add_bonds([p[0] for p in pairs], [p[1] for p in pairs])

    edges = univ_chem.get_edges()
    nma = pt.NormalModeAnalyzer(edges["edge_from"], edges["edge_to"], num_nodes=n_atoms)
    spec_exact = nma.solve_exact(compute_eigenvectors=False)
    evals = np.sort(np.asarray(spec_exact.eigenvalues, dtype=float))
    gp_nma, gpp_nma = spec_exact.moduli(freqs)
    gp_nma = np.asarray(gp_nma, dtype=float) * scale
    gpp_nma = np.asarray(gpp_nma, dtype=float) * scale

    # Identify largest connected component for gel Fiedler value lambda_2
    mat = nma.matrix
    n_comp, comp_labels = connected_components(mat, directed=False)
    comp_sizes = np.bincount(comp_labels)
    gel_id = int(np.argmax(comp_sizes))
    gel_frac = float(comp_sizes[gel_id]) / float(max(1, n_atoms))

    # Extract nonzero eigenvalues
    nz_mask = evals > 1e-10
    nz_evals = evals[nz_mask]
    zero_mode_frac = float(np.sum(~nz_mask)) / float(max(1, n_atoms))

    # Compute gel Fiedler value directly on gel component if needed, or smallest nonzero
    # Note: smallest nonzero of full graph can belong to a finite soluble cluster;
    # solve just the 2 smallest modes of the gel component if multiple components exist.
    if n_comp == 1:
        lambda_2_gel = float(nz_evals[0]) if nz_evals.size > 0 else float("nan")
    else:
        gel_nodes = np.flatnonzero(comp_labels == gel_id)
        if gel_nodes.size >= 3:
            sub_mat = mat[gel_nodes, :][:, gel_nodes]
            nma_gel = pt.NormalModeAnalyzer.from_matrix(sub_mat)
            gel_spec = nma_gel.solve_exact(num_modes=2, decompose_components=False)
            gel_ev = np.sort(np.asarray(gel_spec.eigenvalues, dtype=float))
            gel_nz = gel_ev[gel_ev > 1e-10]
            lambda_2_gel = float(gel_nz[0]) if gel_nz.size > 0 else float("nan")
        else:
            lambda_2_gel = float("nan")

    if nz_evals.size > 0:
        q05, q25, q50, q90 = np.quantile(nz_evals, [0.05, 0.25, 0.50, 0.90])
        frac_slow = float(np.mean(nz_evals < 1e-3))
        frac_mid = float(np.mean((nz_evals >= 1e-3) & (nz_evals < 1e-1)))
        mean_inv_lambda = float(np.mean(1.0 / nz_evals))
    else:
        q05 = q25 = q50 = q90 = float("nan")
        frac_slow = frac_mid = mean_inv_lambda = float("nan")

    return {
        "n_atoms": n_atoms,
        "n_ent": n_ent,
        "g_eq": g_eq,
        "g_eq_sliding": g_eq_sliding,
        "gp_nma": gp_nma,
        "gpp_nma": gpp_nma,
        "evals": evals,
        # Topological descriptors
        "f_prim_loop": f_prim_loop,
        "f_sec_loop": f_sec_loop,
        "f_dangle": f_dangle,
        "f_free": f_free,
        "f_active": f_active,
        "ent_density": ent_density_actual,
        "mean_n": mean_n_actual,
        "dispersity": dispersity_actual,
        "mean_f_eff": mean_f_eff,
        "cycle_rank_density": cycle_rank_density,
        "mean_res": mean_res,
        "gel_frac": gel_frac,
        # Spectral descriptors
        "zero_mode_frac": zero_mode_frac,
        "lambda_2_gel": lambda_2_gel,
        "lambda_q05": float(q05),
        "lambda_q25": float(q25),
        "lambda_q50": float(q50),
        "lambda_q90": float(q90),
        "frac_slow": frac_slow,
        "frac_mid": frac_mid,
        "mean_inv_lambda": mean_inv_lambda,
    }


def _factor_case_to_spec(case: FactorCase, seed: int, box_l: float) -> NetworkSpec:
    """Map a FactorCase enum to its NetworkSpec parameters."""
    # Baseline: L=10.0 nm, N=60, p=0.92, r=1.0, ent_scale=1.0, natural loops, monodisperse
    base = dict(
        box_l=box_l,
        mean_n=60,
        conversion=0.92,
        stoichiometry=1.0,
        ent_scale=1.0,
        p_primary_loop=1.0,
        p_secondary_loop=1.0,
        dispersity=1.0,
        monofunc_frac=0.0,
        seed=seed,
    )
    if case == FactorCase.BASELINE:
        pass
    elif case == FactorCase.NO_ENTANGLEMENTS:
        base["ent_scale"] = 0.0
    elif case == FactorCase.HALF_ENTANGLEMENTS:
        base["ent_scale"] = 0.5
    elif case == FactorCase.HIGH_ENTANGLEMENTS:
        base["ent_scale"] = 1.5
    elif case == FactorCase.NO_PRIMARY_LOOPS:
        base["p_primary_loop"] = 0.0
    elif case == FactorCase.NO_PRIM_SEC_LOOPS:
        base["p_primary_loop"] = 0.0
        base["p_secondary_loop"] = 0.0
    elif case == FactorCase.HIGH_CONVERSION:
        base["conversion"] = 0.98
    elif case == FactorCase.LOW_CONVERSION:
        base["conversion"] = 0.78
    elif case == FactorCase.OFF_STOICH_LOW_R:
        base["stoichiometry"] = 0.80
    elif case == FactorCase.OFF_STOICH_HIGH_R:
        base["stoichiometry"] = 1.25
    elif case == FactorCase.MONOFUNC_DANGLING:
        base["monofunc_frac"] = 0.20
    elif case == FactorCase.SHORT_STRANDS:
        base["mean_n"] = 30
    elif case == FactorCase.LONG_STRANDS:
        base["mean_n"] = 100
    elif case == FactorCase.POLYDISPERSE:
        base["dispersity"] = 2.0
    return NetworkSpec(**base)


def _run_factor_task(
    case_idx: int,
    rep_idx: int,
    spec: NetworkSpec,
    pdms: PdmsParams,
    freqs: np.ndarray,
    compute_sliding: bool,
) -> Tuple[int, int, Dict[str, Any]]:
    res = _evaluate_single_network(
        spec, pdms, freqs, compute_sliding_mehp=compute_sliding
    )
    # Drop raw eigenvalues to keep inter-process IPC light
    res.pop("evals", None)
    return case_idx, rep_idx, res


def _run_ensemble_task(
    sample_idx: int,
    spec: NetworkSpec,
    pdms: PdmsParams,
    freqs: np.ndarray,
) -> Tuple[int, Dict[str, Any]]:
    res = _evaluate_single_network(spec, pdms, freqs, compute_sliding_mehp=False)
    res.pop("evals", None)
    return sample_idx, res


def _run_eigenvector_participation_task(
    rep_idx: int,
    seed: int,
    box_l: float,
    pdms: PdmsParams,
    log_lambda_edges: np.ndarray,
) -> Tuple[int, np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact eigenvectors on a defect-rich PDMS network and project onto topological classes."""
    spec = NetworkSpec(
        box_l=box_l,
        mean_n=50,
        conversion=0.84,
        stoichiometry=1.0,
        ent_scale=1.0,
        p_primary_loop=1.0,
        p_secondary_loop=1.0,
        dispersity=1.0,
        monofunc_frac=0.12,
        seed=seed,
    )
    gen, es, _, _ = _build_network(spec, pdms)
    cu = gen.get_crosslinker_universe()
    univ = gen.get_universe()
    n_atoms = univ.get_nr_of_atoms()

    # Classify atoms into mutually exclusive topological classes:
    # 0: Active backbone, 1: Primary loop, 2: Dangling, 3: Free / soluble
    atom_class = _classify_atoms_topologically(univ, crosslinker_type=2)
    atoms = univ.get_atoms()
    id_to_vidx = {a.get_id(): i for i, a in enumerate(atoms)}

    # Add entanglement bonds and track entangled vertices
    atom_pairs = es.to_atom_pair_entanglements(cu)
    pairs = atom_pairs.pairs_of_atoms
    ent_mask = np.zeros(n_atoms, dtype=bool)
    if pairs:
        univ.add_bonds([p[0] for p in pairs], [p[1] for p in pairs])
        for a1, a2 in pairs:
            if a1 in id_to_vidx:
                ent_mask[id_to_vidx[a1]] = True
            if a2 in id_to_vidx:
                ent_mask[id_to_vidx[a2]] = True

    edges = univ.get_edges()
    nma = pt.NormalModeAnalyzer(edges["edge_from"], edges["edge_to"], num_nodes=n_atoms)
    spec_vec = nma.solve_exact(compute_eigenvectors=True)
    evals = np.asarray(spec_vec.eigenvalues, dtype=float)
    evecs = np.asarray(spec_vec.eigenvectors, dtype=float)  # (N, N), columns=modes

    nz = evals > 1e-10
    nz_evals = evals[nz]
    nz_psi2 = evecs[:, nz] ** 2  # column sums = 1

    # Class participation per mode: (4, n_nz)
    n_classes = 4
    class_part = np.zeros((n_classes, nz_evals.size), dtype=float)
    for c in range(n_classes):
        mask_c = atom_class == c
        if np.any(mask_c):
            class_part[c] = np.sum(nz_psi2[mask_c, :], axis=0)
    ent_part = (
        np.sum(nz_psi2[ent_mask, :], axis=0)
        if np.any(ent_mask)
        else np.zeros(nz_evals.size, dtype=float)
    )

    # Bin across log10(lambda)
    n_bins = len(log_lambda_edges) - 1
    log_ev = np.log10(nz_evals)
    bin_idx = np.digitize(log_ev, log_lambda_edges) - 1

    binned_part = np.full((n_classes + 1, n_bins), np.nan, dtype=float)
    bin_counts = np.zeros(n_bins, dtype=float)
    for b in range(n_bins):
        in_bin = bin_idx == b
        cnt = int(np.sum(in_bin))
        bin_counts[b] = float(cnt)
        if cnt > 0:
            for c in range(n_classes):
                binned_part[c, b] = float(np.mean(class_part[c, in_bin]))
            binned_part[n_classes, b] = float(np.mean(ent_part[in_bin]))

    class_fracs = np.array(
        [float(np.mean(atom_class == c)) for c in range(n_classes)]
        + [float(np.mean(ent_mask))],
        dtype=float,
    )
    return rep_idx, binned_part, bin_counts, class_fracs


def _generate_stratified_ensemble_specs(
    n_samples: int,
    box_l: float,
    base_seed: int,
) -> List[NetworkSpec]:
    """Generate a space-filling Latin-Hypercube ensemble spanning topology space."""
    rng = np.random.default_rng(base_seed)

    def lhs_1d(lo: float, hi: float) -> np.ndarray:
        u = (np.arange(n_samples) + rng.random(n_samples)) / float(n_samples)
        rng.shuffle(u)
        return lo + u * (hi - lo)

    conversions = lhs_1d(0.70, 0.98)
    stoichs = lhs_1d(0.75, 1.30)
    mean_ns = np.rint(lhs_1d(28.0, 92.0)).astype(int)
    dispersities = lhs_1d(1.0, 2.2)
    ent_scales = lhs_1d(0.0, 1.5)
    # 25% of samples have explicit monofunctional dangling chains (0 to 0.25)
    monofunc_raw = lhs_1d(0.0, 1.0)
    monofunc_fracs = np.where(
        monofunc_raw > 0.65, (monofunc_raw - 0.65) / 0.35 * 0.25, 0.0
    )
    # Mix of loop probabilities: 30% no primary loops, 20% no primary+secondary, 50% natural
    loop_draw = lhs_1d(0.0, 1.0)
    p1_vals = np.where(loop_draw < 0.50, 0.0, 1.0)
    p2_vals = np.where(loop_draw < 0.25, 0.0, 1.0)

    specs: List[NetworkSpec] = []
    for i in range(n_samples):
        specs.append(
            NetworkSpec(
                box_l=box_l,
                mean_n=int(mean_ns[i]),
                conversion=float(conversions[i]),
                stoichiometry=float(stoichs[i]),
                ent_scale=float(ent_scales[i]),
                p_primary_loop=float(p1_vals[i]),
                p_secondary_loop=float(p2_vals[i]),
                dispersity=float(dispersities[i]),
                monofunc_frac=float(monofunc_fracs[i]),
                seed=base_seed + 1000 + i * 17,
            )
        )
    return specs


def _standardized_ols(x: np.ndarray, y: np.ndarray) -> Tuple[np.ndarray, float]:
    """Fit standardized OLS regression y_z = X_z @ beta and return (beta, R^2)."""
    valid = np.isfinite(y) & np.all(np.isfinite(x), axis=1)
    x_valid = x[valid]
    yv = y[valid]
    if x_valid.shape[0] < x_valid.shape[1] + 2:
        return np.full(x.shape[1], np.nan), float("nan")
    x_std = np.std(x_valid, axis=0)
    x_std = np.where(x_std < 1e-12, 1.0, x_std)
    x_standardized = (x_valid - np.mean(x_valid, axis=0)) / x_std
    y_std = float(np.std(yv))
    if y_std < 1e-12:
        return np.zeros(x.shape[1]), 0.0
    yz = (yv - float(np.mean(yv))) / y_std
    beta, _, _, _ = np.linalg.lstsq(x_standardized, yz, rcond=None)
    y_hat = x_standardized @ beta
    r2 = float(1.0 - np.sum((yz - y_hat) ** 2) / np.sum(yz**2))
    return beta, r2


def run_topology_viscoelasticity_study(
    max_workers: Optional[int] = None,
    n_factor_reps: int = 8,
    n_ensemble_samples: int = 84,
    n_evec_reps: int = 6,
    box_l: float = 10.0,
) -> Dict[str, Any]:
    """Run the complete topology, eigenvalue & viscoelasticity study."""
    configure_process_threading()
    workers = resolve_max_workers(max_workers)
    pdms = _load_pdms_params()

    freqs = np.logspace(-5, 1, 90)
    idx_low = int(np.argmin(np.abs(freqs - 1e-4)))
    idx_mid = int(np.argmin(np.abs(freqs - 1e-2)))
    idx_high = int(np.argmin(np.abs(freqs - 1.0)))

    n_cases = len(FACTOR_CASE_ORDER)
    n_freqs = freqs.size

    # Storage for Study A: Factor ablation
    fac_g_eq = np.zeros((n_cases, n_factor_reps), dtype=float)
    fac_g_eq_sliding = np.zeros((n_cases, n_factor_reps), dtype=float)
    fac_gp = np.zeros((n_cases, n_factor_reps, n_freqs), dtype=float)
    fac_gpp = np.zeros((n_cases, n_factor_reps, n_freqs), dtype=float)
    fac_f_prim = np.zeros((n_cases, n_factor_reps), dtype=float)
    fac_f_sec = np.zeros((n_cases, n_factor_reps), dtype=float)
    fac_f_dangle = np.zeros((n_cases, n_factor_reps), dtype=float)
    fac_f_free = np.zeros((n_cases, n_factor_reps), dtype=float)
    fac_f_active = np.zeros((n_cases, n_factor_reps), dtype=float)
    fac_ent_dens = np.zeros((n_cases, n_factor_reps), dtype=float)
    fac_n_atoms = np.zeros((n_cases, n_factor_reps), dtype=float)

    # Storage for Study B: Diverse ensemble
    ens_specs = _generate_stratified_ensemble_specs(
        n_ensemble_samples, box_l=box_l, base_seed=54321
    )
    topo_keys = [
        "ent_density",
        "f_prim_loop",
        "f_sec_loop",
        "f_dangle",
        "f_free",
        "f_active",
        "mean_n",
        "dispersity",
        "mean_f_eff",
        "cycle_rank_density",
        "mean_res",
    ]
    spec_keys = [
        "zero_mode_frac",
        "lambda_2_gel",
        "lambda_q05",
        "lambda_q25",
        "lambda_q50",
        "lambda_q90",
        "frac_slow",
        "frac_mid",
        "mean_inv_lambda",
    ]
    visco_keys = [
        "g_eq",
        "gp_total_low",
        "gp_nma_mid",
        "gpp_low",
        "gpp_mid",
        "gpp_high",
        "tan_delta_low",
    ]
    ens_topo = np.zeros((n_ensemble_samples, len(topo_keys)), dtype=float)
    ens_spec = np.zeros((n_ensemble_samples, len(spec_keys)), dtype=float)
    ens_visco = np.zeros((n_ensemble_samples, len(visco_keys)), dtype=float)

    # Storage for Study C: Mode-resolved eigenvector participation
    log_lambda_edges = np.linspace(-5.5, 0.7, 25)
    log_lambda_centers = 0.5 * (log_lambda_edges[:-1] + log_lambda_edges[1:])
    evec_binned_part = np.zeros((n_evec_reps, 5, len(log_lambda_centers)), dtype=float)
    evec_bin_counts = np.zeros((n_evec_reps, len(log_lambda_centers)), dtype=float)
    evec_class_fracs = np.zeros((n_evec_reps, 5), dtype=float)

    t_start = time.perf_counter()
    print(
        f"Running Topology & Viscoelasticity study on {workers} workers "
        f"({n_cases}x{n_factor_reps} factor cases, {n_ensemble_samples} ensemble networks, "
        f"{n_evec_reps} eigenvector realizations)..."
    )

    with ProcessPoolExecutor(
        max_workers=workers, initializer=worker_process_initializer
    ) as executor:
        # Submit Study A
        fac_futures = []
        for c_idx, case in enumerate(FACTOR_CASE_ORDER):
            for r_idx in range(n_factor_reps):
                seed = 10000 + c_idx * 100 + r_idx * 13
                spec = _factor_case_to_spec(case, seed=seed, box_l=box_l)
                fac_futures.append(
                    executor.submit(
                        _run_factor_task,
                        c_idx,
                        r_idx,
                        spec,
                        pdms,
                        freqs,
                        case == FactorCase.BASELINE,
                    )
                )

        # Submit Study B
        ens_futures = [
            executor.submit(_run_ensemble_task, i, spec, pdms, freqs)
            for i, spec in enumerate(ens_specs)
        ]

        # Submit Study C
        evec_futures = [
            executor.submit(
                _run_eigenvector_participation_task,
                r_idx,
                90000 + r_idx * 31,
                box_l,
                pdms,
                log_lambda_edges,
            )
            for r_idx in range(n_evec_reps)
        ]

        for fut in as_completed(fac_futures):
            c_idx, r_idx, res = fut.result()
            fac_g_eq[c_idx, r_idx] = res["g_eq"]
            fac_g_eq_sliding[c_idx, r_idx] = res["g_eq_sliding"]
            fac_gp[c_idx, r_idx] = res["gp_nma"]
            fac_gpp[c_idx, r_idx] = res["gpp_nma"]
            fac_f_prim[c_idx, r_idx] = res["f_prim_loop"]
            fac_f_sec[c_idx, r_idx] = res["f_sec_loop"]
            fac_f_dangle[c_idx, r_idx] = res["f_dangle"]
            fac_f_free[c_idx, r_idx] = res["f_free"]
            fac_f_active[c_idx, r_idx] = res["f_active"]
            fac_ent_dens[c_idx, r_idx] = res["ent_density"]
            fac_n_atoms[c_idx, r_idx] = res["n_atoms"]

        for fut in as_completed(ens_futures):
            s_idx, res = fut.result()
            for j, k in enumerate(topo_keys):
                ens_topo[s_idx, j] = res[k]
            for j, k in enumerate(spec_keys):
                ens_spec[s_idx, j] = res[k]
            gp_tot_low = res["g_eq"] + float(res["gp_nma"][idx_low])
            gpp_low = float(res["gpp_nma"][idx_low])
            ens_visco[s_idx, :] = [
                res["g_eq"],
                gp_tot_low,
                float(res["gp_nma"][idx_mid]),
                gpp_low,
                float(res["gpp_nma"][idx_mid]),
                float(res["gpp_nma"][idx_high]),
                gpp_low / max(gp_tot_low, 1e-12),
            ]

        for fut in as_completed(evec_futures):
            r_idx, b_part, b_cnt, c_fracs = fut.result()
            evec_binned_part[r_idx] = b_part
            evec_bin_counts[r_idx] = b_cnt
            evec_class_fracs[r_idx] = c_fracs

    elapsed = time.perf_counter() - t_start
    print(f"Completed study in {elapsed:.1f} s.")

    # Compute Study A ensemble statistics
    g_eq_stats = compute_ensemble_statistics(fac_g_eq, axis=1)
    g_eq_slide_stats = compute_ensemble_statistics(fac_g_eq_sliding, axis=1)
    gp_stats = compute_ensemble_statistics(fac_gp, axis=1)
    gpp_stats = compute_ensemble_statistics(fac_gpp, axis=1)
    gp_total = fac_g_eq[:, :, None] + fac_gp
    gp_total_stats = compute_ensemble_statistics(gp_total, axis=1)

    # Compute Study B Spearman correlation matrices
    # 1) Topology vs Spectral features
    n_topo = len(topo_keys)
    n_spec = len(spec_keys)
    n_visco = len(visco_keys)
    corr_topo_spec = np.zeros((n_topo, n_spec), dtype=float)
    corr_topo_visco = np.zeros((n_topo, n_visco), dtype=float)
    corr_spec_visco = np.zeros((n_spec, n_visco), dtype=float)

    for i in range(n_topo):
        for j in range(n_spec):
            rho, _ = spearmanr(ens_topo[:, i], ens_spec[:, j], nan_policy="omit")
            corr_topo_spec[i, j] = float(rho)
        for j in range(n_visco):
            rho, _ = spearmanr(ens_topo[:, i], ens_visco[:, j], nan_policy="omit")
            corr_topo_visco[i, j] = float(rho)
    for i in range(n_spec):
        for j in range(n_visco):
            rho, _ = spearmanr(ens_spec[:, i], ens_visco[:, j], nan_policy="omit")
            corr_spec_visco[i, j] = float(rho)

    # Standardized OLS regression of key targets on independent topological predictors
    reg_predictor_keys = [
        "ent_density",
        "f_prim_loop",
        "f_sec_loop",
        "f_dangle",
        "f_free",
        "mean_n",
        "dispersity",
    ]
    pred_indices = [topo_keys.index(k) for k in reg_predictor_keys]
    x_reg = ens_topo[:, pred_indices]
    reg_target_keys = ["g_eq", "gp_total_low", "gpp_low", "gpp_mid", "lambda_q05"]
    reg_betas = np.zeros((len(reg_target_keys), len(reg_predictor_keys)), dtype=float)
    reg_r2 = np.zeros(len(reg_target_keys), dtype=float)
    for t_idx, t_key in enumerate(reg_target_keys):
        if t_key in visco_keys:
            y_target = ens_visco[:, visco_keys.index(t_key)]
        else:
            y_target = np.log10(np.maximum(ens_spec[:, spec_keys.index(t_key)], 1e-12))
        beta, r2 = _standardized_ols(x_reg, y_target)
        reg_betas[t_idx] = beta
        reg_r2[t_idx] = r2

    # Compute Study C ensemble averages (ignoring empty bins without warnings)
    evec_part_mean = np.full(evec_binned_part.shape[1:], np.nan, dtype=float)
    evec_part_std = np.full(evec_binned_part.shape[1:], np.nan, dtype=float)
    for c_i in range(evec_binned_part.shape[1]):
        for b_i in range(evec_binned_part.shape[2]):
            vals = evec_binned_part[:, c_i, b_i]
            finite = vals[np.isfinite(vals)]
            if finite.size > 0:
                evec_part_mean[c_i, b_i] = float(np.mean(finite))
                evec_part_std[c_i, b_i] = float(np.std(finite))
    evec_counts_mean = np.mean(evec_bin_counts, axis=0)
    evec_class_fracs_mean = np.mean(evec_class_fracs, axis=0)

    return {
        "box_l": np.array(box_l, dtype=float),
        "freqs": freqs,
        "idx_low": np.array(idx_low, dtype=int),
        "idx_mid": np.array(idx_mid, dtype=int),
        "idx_high": np.array(idx_high, dtype=int),
        "elapsed_s": np.array(elapsed, dtype=float),
        # Study A
        "factor_names": np.array([c.value for c in FACTOR_CASE_ORDER]),
        "fac_g_eq_mean": g_eq_stats["mean"],
        "fac_g_eq_ci": g_eq_stats["ci"],
        "fac_g_eq_sliding_mean": g_eq_slide_stats["mean"],
        "fac_g_eq_sliding_ci": g_eq_slide_stats["ci"],
        "fac_gp_mean": gp_stats["mean"],
        "fac_gp_ci": gp_stats["ci"],
        "fac_gp_total_mean": gp_total_stats["mean"],
        "fac_gp_total_ci": gp_total_stats["ci"],
        "fac_gpp_mean": gpp_stats["mean"],
        "fac_gpp_ci": gpp_stats["ci"],
        "fac_f_prim_mean": np.mean(fac_f_prim, axis=1),
        "fac_f_sec_mean": np.mean(fac_f_sec, axis=1),
        "fac_f_dangle_mean": np.mean(fac_f_dangle, axis=1),
        "fac_f_free_mean": np.mean(fac_f_free, axis=1),
        "fac_f_active_mean": np.mean(fac_f_active, axis=1),
        "fac_ent_dens_mean": np.mean(fac_ent_dens, axis=1),
        "fac_n_atoms_mean": np.mean(fac_n_atoms, axis=1),
        # Study B
        "topo_keys": np.array(topo_keys),
        "spec_keys": np.array(spec_keys),
        "visco_keys": np.array(visco_keys),
        "ens_topo": ens_topo,
        "ens_spec": ens_spec,
        "ens_visco": ens_visco,
        "corr_topo_spec": corr_topo_spec,
        "corr_topo_visco": corr_topo_visco,
        "corr_spec_visco": corr_spec_visco,
        "reg_predictor_keys": np.array(reg_predictor_keys),
        "reg_target_keys": np.array(reg_target_keys),
        "reg_betas": reg_betas,
        "reg_r2": reg_r2,
        # Study C
        "log_lambda_edges": log_lambda_edges,
        "log_lambda_centers": log_lambda_centers,
        "evec_class_names": np.array(
            [
                "active_backbone",
                "primary_loop",
                "dangling",
                "free_soluble",
                "entangled_beads",
            ]
        ),
        "evec_part_mean": evec_part_mean,
        "evec_part_std": evec_part_std,
        "evec_counts_mean": evec_counts_mean,
        "evec_class_fracs_mean": evec_class_fracs_mean,
    }
