#!/usr/bin/env python
r"""
Topological Loop-Catenation Entanglement Detection vs. PDMS Parameters
======================================================================

An entanglement that cannot unravel without chain scission or end-slippage
must involve mutually linked polymer loops (nonzero topological Gauss linking
number :math:`|\mathrm{Lk}| \ge 1`). Earlier rough prototypes suffered from
three issues:

1. **Exponential cycle explosion**: Enumerating all simple cycles on atomistic
   graphs scales poorly and repeats the same physical crossing across dozens
   of composite cycles.
2. **Reverse-wrapping false positives**: Unlinked strand pokes that cross a
   loop spanning disk twice (entering ``+1`` and exiting ``-1``) have
   unsigned intersection count :math:`\ge 2` despite net :math:`\mathrm{Lk} = 0`.
3. **PBC tearing and vertex-indexing bugs**: Naive coordinate wrapping breaks
   triangles larger than half the box size :math:`L/2`.

:func:`~pylimer_tools_cpp.detect_loop_entanglements` resolves these by:

- Walking degree-2 contours into an :math:`O(N_{\text{strands}})` reduced
  crosslinker multigraph and pruning 1-core trees/dangling strands,
- Extracting short contractible cycles via bounded meet-in-the-middle search
  and a :math:`\mathrm{GF}(2)` minimum cycle basis
  (:class:`~pylimer_tools_cpp.LoopCycleMode`),
- Computing exact periodic lattice shifts and signed Gauss linking numbers
  (:func:`~pylimer_tools_cpp.Universe.find_loop_entanglements`), and
- Deduplicating multi-cycle crossings per oriented strand pair before assigning
  unique degree-2 atom pairs compatible with :class:`~pylimer_tools_cpp.MEHPSimulator`.

Here we validate these topological invariants on controlled motifs and evaluate
resulting entanglement densities and shear moduli :math:`G` against PDMS
Gaussian bead-spring parameters
(:math:`\rho_{\text{ent}} \approx 0.0608\,\text{nm}^{-3}`, sampling cutoff
:math:`d_c \approx 2.59\,\text{nm}`).
"""

from __future__ import annotations

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    _sa_dir = str(Path(__file__).resolve().parent)
    for _p in (_examples_dir, _sa_dir):
        if _p not in sys.path:
            sys.path.insert(0, _p)

from _example_cache import (  # noqa: E402
    format_benchmark_footnote,
    get_example_cache_path,
    load_or_compute_cache,
)
from _loop_entanglement_pdms_runner import (  # noqa: E402
    _extract_pdms_constants,
    run_pdms_loop_entanglement_study,
)
import pylimer_tools_cpp as pt  # noqa: E402


def _build_motif_universe(
    atoms: list[tuple[int, float, float, float]],
    bonds: list[tuple[int, int]],
    box_l: float = 25.0,
) -> pt.Universe:
    """Create a periodic Universe from (type, x, y, z) and 1-based bonds."""
    universe = pt.Universe(box_l, box_l, box_l)
    n = len(atoms)
    zeros = [0] * n
    universe.add_atoms(
        list(range(1, n + 1)),
        [a[0] for a in atoms],
        [a[1] for a in atoms],
        [a[2] for a in atoms],
        [a[3] for a in atoms],
        zeros,
        zeros,
        zeros,
    )
    universe.add_bonds([b[0] for b in bonds], [b[1] for b in bonds])
    return universe


# %%
# Live Geometric Validation: Hopf Link, Reverse-Wrapping Poke, & Multi-Cycle Cage
# -------------------------------------------------------------------------------
# First we verify three exact topological benchmarks directly:
#
# - **Hopf link**: two mutually linked loops give :math:`|\mathrm{Lk}| = 1`
#   and 1 detected entanglement.
# - **Reverse-wrapped poke**: a loop passes through another loop twice with
#   opposite orientation (:math:`+1` and :math:`-1`), yielding unsigned hits
#   :math:`\ge 2` but zero net linking number and 0 entanglements.
# - **3-strand multi-cycle cage**: one loop hooks a single strand shared by two
#   parallel cycles; multi-cycle pairs share that physical strand crossing, yet
#   strand-pair deduplication collapses them cleanly to 1 entanglement.

u_hopf = _build_motif_universe(
    atoms=[
        (2, 8.0, 10.0, 10.0),
        (1, 10.0, 8.0, 10.0),
        (1, 12.0, 10.0, 10.0),
        (1, 10.0, 12.0, 10.0),
        (2, 14.0, 10.0, 10.0),
        (1, 12.0, 10.0, 12.0),
        (1, 10.0, 10.0, 12.0),
        (1, 10.0, 10.0, 8.0),
        (1, 12.0, 10.0, 8.0),
    ],
    bonds=[(1, 2), (2, 3), (3, 4), (4, 1), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5)],
)
res_hopf = pt.detect_loop_entanglements(u_hopf, crosslinker_type=2, max_cycle_order=6)

u_poke = _build_motif_universe(
    atoms=[
        (2, 7.0, 10.0, 10.0),
        (1, 10.0, 7.0, 10.0),
        (1, 13.0, 10.0, 10.0),
        (1, 10.0, 13.0, 10.0),
        (2, 10.0, 10.0, 14.0),
        (1, 10.5, 10.0, 11.5),
        (1, 10.5, 10.0, 8.5),
        (1, 9.5, 10.0, 8.5),
        (1, 9.5, 10.0, 11.5),
    ],
    bonds=[(1, 2), (2, 3), (3, 4), (4, 1), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5)],
)
res_poke = pt.detect_loop_entanglements(u_poke, crosslinker_type=2, max_cycle_order=6)

u_cage = _build_motif_universe(
    atoms=[
        (2, 10.0, 10.0, 12.0),
        (2, 14.0, 10.0, 12.0),
        (1, 11.3, 10.0, 14.0),
        (1, 12.7, 10.0, 14.0),
        (1, 11.3, 9.0, 10.0),
        (1, 12.7, 9.0, 10.0),
        (1, 11.3, 11.0, 10.0),
        (1, 12.7, 11.0, 10.0),
        (2, 12.0, 10.0, 16.0),
        (1, 12.0, 9.5, 14.5),
        (1, 12.0, 9.5, 12.8),
        (1, 12.0, 10.5, 12.8),
        (1, 12.0, 10.5, 14.5),
    ],
    bonds=[
        (1, 3),
        (3, 4),
        (4, 2),
        (1, 5),
        (5, 6),
        (6, 2),
        (1, 7),
        (7, 8),
        (8, 2),
        (9, 10),
        (10, 11),
        (11, 12),
        (12, 13),
        (13, 9),
    ],
)
res_cage = pt.detect_loop_entanglements(
    u_cage,
    crosslinker_type=2,
    max_cycle_order=6,
    cycle_mode=pt.LoopCycleMode.MINIMAL_PER_STRAND,
)

print("Benchmark Motif        | Unsigned Hits | Linked Pairs | Deduplicated")
print("-" * 70)
print(
    f"{'Hopf link (|Lk|=1)':<22} | {res_hopf.nr_of_unsigned_intersections:>13d} | "
    f"{res_hopf.nr_of_linked_cycle_pairs:>12d} | {len(res_hopf):>12d}"
)
print(
    f"{'Reverse poke (Lk=0)':<22} | {res_poke.nr_of_unsigned_intersections:>13d} | "
    f"{res_poke.nr_of_linked_cycle_pairs:>12d} | {len(res_poke):>12d}"
)
print(
    f"{'3-strand cage dedup':<22} | {res_cage.nr_of_unsigned_intersections:>13d} | "
    f"{res_cage.nr_of_linked_cycle_pairs:>12d} | {len(res_cage):>12d}"
)

pdms_const = _extract_pdms_constants()
demo_l = 15.0
demo_vol = demo_l**3
demo_n_strands = int(round(pdms_const["rho_bead"] * demo_vol / (60 + 0.5)))
demo_gen = pt.MCUniverseGenerator(demo_l, demo_l, demo_l)
demo_gen.set_seed(123)
demo_gen.config_nr_of_mc_steps(0)
demo_gen.set_bead_distance(pdms_const["b"])
demo_gen.set_mean_squared_bead_distance(pdms_const["b2"])
demo_gen.add_strands(demo_n_strands, [60] * demo_n_strands)
demo_gen.add_crosslinkers(int(round(0.5 * demo_n_strands)), 4)
demo_gen.link_strands_to_conversion(0.92)
u_demo = demo_gen.get_universe()
res_demo = pt.detect_loop_entanglements(
    u_demo,
    crosslinker_type=2,
    max_cycle_order=8,
    upper_cutoff=pdms_const["d_cutoff"],
)
print(
    f"\nLive PDMS box (L={demo_l:.0f} nm, N=60, p=0.92): "
    f"{res_demo.nr_of_cycles} MCB cycles, "
    f"rho_loop(d <= d_c) = {len(res_demo) / demo_vol:.4f} nm^-3 "
    f"(vs rho_ent_PDMS = {pdms_const['rho_ent']:.4f} nm^-3)"
)

# %%
# Ensemble PDMS Study: Pipeline Reduction, MCB vs. Per-Strand, & Conversion
# -------------------------------------------------------------------------
# Loading precomputed multi-seed PDMS ensembles (use ``--recompute`` to
# regenerate), we compare each pipeline stage across conversion
# :math:`p \in [0.74, 0.97]`:
#
# - **Left**: Signed Gauss linking removes unlinked pokes (reducing raw
#   unsigned hits), and strand-pair deduplication under a GF(2) minimum cycle
#   basis brings the density directly into the :math:`10^{-2}\text{–}10^{-1}\,\text{nm}^{-3}`
#   regime alongside PDMS :math:`\rho_{\text{ent}} \approx 0.0608\,\text{nm}^{-3}`
#   and Langley-trapped :math:`\rho_{\text{ent}} T_e(p)`. Error bars indicate
#   95% Student-t confidence intervals (95% Student-t CI) across independent
#   seeds.
# - **Right**: Keeping the shortest cycles of every strand, also if they are
#   redundant (``MINIMAL_PER_STRAND``), gives the same result as
#   ``MINIMUM_CYCLE_BASIS`` at low conversion, where cycles rarely share strands.
#   Close to full conversion, it finds somewhat more cycles, a higher density,
#   and takes longer.

cache_path = get_example_cache_path(
    "loop_entanglement_pdms_cache.npz", "structure_analysis"
)
data = load_or_compute_cache(cache_path, run_pdms_loop_entanglement_study)

conv = data["conversions"]
rho_ent_pdms = float(data["rho_ent_pdms"])
d_cutoff = float(data["d_cutoff_pdms"])
tight_cut = float(data["tight_cutoff"])
conv_box_l = float(data["conv_box_l"])
conv_strand_len = int(data["conv_strand_len"])
n_conv_seeds = int(data["conv_seeds"])
basis_box_l = float(data["basis_box_l"])
n_basis_seeds = int(data["basis_seeds"])
len_box_l = float(data["len_box_l"])
len_conv = float(data["len_conv"])
n_len_seeds = int(data["len_seeds"])

fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9))

ax = axes[0]
ax.plot(
    conv,
    data["conv_rho_unsigned_mean"],
    "o--",
    label=r"Unsigned ray-triangle hits / $V$",
)
ax.plot(
    conv,
    data["conv_rho_linked_pairs_mean"],
    "s--",
    label=r"Linked MCB cycle pairs ($|\mathrm{Lk}|\geq 1$) / $V$",
)
ax.errorbar(
    conv,
    data["conv_rho_loop_dc_mean"],
    yerr=data["conv_rho_loop_dc_ci"],
    fmt="D-",
    capsize=3,
    linewidth=2.0,
    label=rf"Deduplicated MCB ($d_{{\min}}\leq d_c={d_cutoff:.2f}\,\mathrm{{nm}}$, 95% Student-t CI)",
)
ax.errorbar(
    conv,
    data["conv_rho_loop_tight_mean"],
    yerr=data["conv_rho_loop_tight_ci"],
    fmt="v:",
    capsize=3,
    label=rf"Tight contact ($d_{{\min}}\leq {tight_cut:.1f}\,\mathrm{{nm}}$, 95% Student-t CI)",
)
ax.plot(
    conv,
    data["rho_ent_langley"],
    "k:",
    linewidth=2.0,
    label=r"PDMS $\rho_{\mathrm{ent}} T_e(p)$ (Langley)",
)
ax.axhline(
    rho_ent_pdms,
    color="tab:gray",
    linestyle="-.",
    label=rf"PDMS $\rho_{{\mathrm{{ent}}}} = {rho_ent_pdms:.4f}\,\mathrm{{nm}}^{{-3}}$",
)
ax.set_xlabel(r"Cross-link conversion $p$")
ax.set_ylabel(r"Number density [$\mathrm{nm}^{-3}$]")
ax.set_title(
    rf"Pipeline Filtering vs. PDMS $\rho_{{\mathrm{{ent}}}}$ "
    rf"($L={conv_box_l:.0f}\,\mathrm{{nm}}, N={conv_strand_len}$, {n_conv_seeds} seeds)"
)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=7.5)

ax2 = axes[1]
ax2.errorbar(
    conv,
    data["basis_rho_mcb_mean"],
    yerr=data["basis_rho_mcb_ci"],
    fmt="D-",
    capsize=3,
    label=r"$\mathrm{GF}(2)$ MCB density (95% Student-t CI)",
)
ax2.errorbar(
    conv,
    data["basis_rho_per_strand_mean"],
    yerr=data["basis_rho_per_strand_ci"],
    fmt="s--",
    capsize=3,
    label=r"Per-strand cycles, no MCB pruning (95% Student-t CI)",
)
ax2.axhline(
    rho_ent_pdms,
    color="k",
    linestyle=":",
    label=rf"PDMS $\rho_{{\mathrm{{ent}}}} = {rho_ent_pdms:.4f}\,\mathrm{{nm}}^{{-3}}$",
)
ax2_t = ax2.twinx()
speedup = data["basis_time_per_strand_mean"] / np.maximum(
    data["basis_time_mcb_mean"], 1e-6
)
ax2_t.plot(
    conv,
    speedup,
    "^:",
    color="tab:purple",
    label="MCB speedup (right axis)",
)
ax2_t.set_ylabel(r"MCB runtime speedup ($\times$)", color="tab:purple")
ax2_t.tick_params(axis="y", labelcolor="tab:purple")
ax2.set_xlabel(r"Cross-link conversion $p$")
ax2.set_ylabel(r"Detected density [$\mathrm{nm}^{-3}$]")
ax2.set_title(
    rf"Cycle Basis Effect ($L={basis_box_l:.1f}\,\mathrm{{nm}}, N={conv_strand_len}$, "
    rf"{n_basis_seeds} seeds)"
)
ax2.grid(True, alpha=0.3)
h1, l1 = ax2.get_legend_handles_labels()
h2, l2 = ax2_t.get_legend_handles_labels()
ax2.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="upper left")

plt.tight_layout()
plt.show()

# %%
# Chain-Length Scaling & Minimum Crossing Distance Distribution
# -------------------------------------------------------------
# Evaluating Gaussian PDMS networks across precursor strand lengths
# :math:`N \in \{30, 60, 100, 150\}` at :math:`p = 0.92` shows that linked
# MCB cycles enclose strands tightly within the polymer mesh: the median closest
# bead-pair distance :math:`d_{\min}` is :math:`\sim 0.25\text{–}0.32\,\mathrm{nm}`
# (well below :math:`d_c \approx 2.59\,\mathrm{nm}`), so nearly all topological
# loop crossings are already physically localized contacts. In this
# non-excluded-volume Gaussian melt, the detected loop-catenation density
# spans :math:`0.037\text{–}0.083\,\mathrm{nm}^{-3}` (error bars show 95%
# Student-t CI across 5 independent seeds)—straddling
# :math:`\rho_{\text{ent, PDMS}} \approx 0.0608\,\mathrm{nm}^{-3}`.

n_vals = data["chain_lengths"]

fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9))

ax = axes[0]
ax.errorbar(
    n_vals,
    data["len_rho_loop_dc_mean"],
    yerr=data["len_rho_loop_dc_ci"],
    fmt="D-",
    capsize=3,
    label=rf"Deduplicated MCB ($d_{{\min}} \leq d_c={d_cutoff:.2f}\,\mathrm{{nm}}$, 95% Student-t CI)",
)
ax.errorbar(
    n_vals,
    data["len_rho_loop_tight_mean"],
    yerr=data["len_rho_loop_tight_ci"],
    fmt="v:",
    capsize=3,
    label=rf"Tight contact ($d_{{\min}} \leq {tight_cut:.1f}\,\mathrm{{nm}}$, 95% Student-t CI)",
)
ax.axhline(
    rho_ent_pdms,
    color="k",
    linestyle="--",
    label=rf"PDMS $\rho_{{\mathrm{{ent}}}} = {rho_ent_pdms:.4f}\,\mathrm{{nm}}^{{-3}}$",
)
ax.set_xlabel(r"Precursor strand length $N$ [beads]")
ax.set_ylabel(r"Loop entanglement density [$\mathrm{nm}^{-3}$]")
ax.set_title(
    rf"Chain-Length Dependence ($L={len_box_l:.0f}\,\mathrm{{nm}}, p = {len_conv:.2f}$, "
    rf"{n_len_seeds} seeds)"
)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=7.5)

ax2 = axes[1]
bins = np.linspace(0.0, 3.0, 31)
med_n60 = float(np.median(data["dists_n60"]))
med_n150 = float(np.median(data["dists_n150"]))
ax2.hist(
    np.clip(data["dists_n60"], 0.0, 3.0),
    bins=bins,
    density=True,
    alpha=0.55,
    label=rf"$N = 60$ (median={med_n60:.2f} nm)",
)
ax2.hist(
    np.clip(data["dists_n150"], 0.0, 3.0),
    bins=bins,
    density=True,
    alpha=0.55,
    label=rf"$N = 150$ (median={med_n150:.2f} nm)",
)
ax2.axvline(
    d_cutoff,
    color="crimson",
    linestyle="--",
    linewidth=2.0,
    label=rf"PDMS cutoff $d_c = {d_cutoff:.2f}\,\mathrm{{nm}}$",
)
ax2.set_xlabel(r"Closest bead-pair distance $d_{\min}$ [nm]")
ax2.set_ylabel("Probability density [1/nm]")
ax2.set_title(r"Distribution of Minimal Crossing Distances $d_{\min}$")
ax2.grid(True, alpha=0.3)
ax2.legend(fontsize=8)

plt.tight_layout()
plt.show()

# %%
# Equilibrium Shear Modulus :math:`G(p)` via MEHP Force Balance
# -------------------------------------------------------------
# Feeding the detected ``atom_pair_entanglements`` directly into
# :class:`~pylimer_tools_cpp.MEHPSimulator` (``EntanglementMode.MERGED_LINKS``)
# measures the mechanical stiffness contributed by topologically permanent loop
# catenations alongside the phantom network, calibrated PDMS random sampling,
# and analytical Miller-Macosko + Langley theory (error bars show 95% Student-t CI).

fig, ax = plt.subplots(figsize=(7.2, 5.0))
ax.errorbar(
    conv,
    data["conv_g_phantom_mean"],
    yerr=data["conv_g_phantom_ci"],
    fmt="o--",
    capsize=3,
    label="MEHP phantom (no entanglements, 95% Student-t CI)",
)
ax.errorbar(
    conv,
    data["conv_g_loop_dc_mean"],
    yerr=data["conv_g_loop_dc_ci"],
    fmt="D-",
    capsize=3,
    label=r"MEHP + loop detection ($d_{\min}\leq d_c$, 95% Student-t CI)",
)
ax.errorbar(
    conv,
    data["conv_g_loop_tight_mean"],
    yerr=data["conv_g_loop_tight_ci"],
    fmt="v:",
    capsize=3,
    label=rf"MEHP + loop detection ($d_{{\min}}\leq {tight_cut:.1f}\,\mathrm{{nm}}$, 95% Student-t CI)",
)
ax.errorbar(
    conv,
    data["conv_g_rand_mean"],
    yerr=data["conv_g_rand_ci"],
    fmt="s-",
    capsize=3,
    label=r"MEHP + calibrated random sampling ($\rho_{\mathrm{ent,PDMS}}$, 95% Student-t CI)",
)
ax.plot(
    conv,
    data["g_ph_mmt"],
    "k:",
    linewidth=1.6,
    label=r"MMT phantom $G_{\mathrm{ph}}$",
)
ax.plot(
    conv,
    data["g_tot_mmt"],
    "k-",
    linewidth=1.8,
    label=r"MMT + Langley $G_{\mathrm{ph}} + G_e T_e$",
)
ax.set_xlabel(r"Cross-link conversion $p$")
ax.set_ylabel("Equilibrium shear modulus $G$ [MPa]")
ax.set_title(
    rf"PDMS Shear Modulus from Loop Catenations vs. Reference Models "
    rf"($N={conv_strand_len}$, {n_conv_seeds} seeds)"
)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=7.5)
plt.tight_layout()
plt.show()

rho_len_min = float(np.min(data["len_rho_loop_dc_mean"]))
rho_len_max = float(np.max(data["len_rho_loop_dc_mean"]))
print(
    f"\nChain-length scan (L={len_box_l:.0f} nm, p={len_conv:.2f}, "
    f"{n_len_seeds} seeds, 95% Student-t CI): "
    f"rho_loop(d <= d_c) spans {rho_len_min:.3f} to {rho_len_max:.3f} nm^-3; "
    f"median d_min = {med_n60:.2f} nm (N=60), {med_n150:.2f} nm (N=150)."
)
print(f"\n{format_benchmark_footnote(data)}")
