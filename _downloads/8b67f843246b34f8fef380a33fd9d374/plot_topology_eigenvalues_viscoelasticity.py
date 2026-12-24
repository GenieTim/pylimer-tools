#!/usr/bin/env python
r"""
Topological Drivers of Viscoelasticity and Normal Mode Eigenvalue Correlations
==============================================================================

What topological features most strongly govern a polymer network's equilibrium
shear modulus :math:`G_{\text{eq}}`, storage modulus :math:`G'(\omega)`, and
loss modulus :math:`G''(\omega)`—and how do those features imprint themselves
onto the Normal Mode Analysis (NMA) eigenvalue spectrum :math:`\{\lambda_i\}`?

This example combines :class:`~pylimer_tools_cpp.MCUniverseGenerator`,
:class:`~pylimer_tools_cpp.MEHPSimulator` (:cite:t:`gusev_numerical_2019`,
:cite:t:`bernhard_phantom_2025`), :class:`~pylimer_tools_cpp.NormalModeAnalyzer`
(:cite:t:`gusev_molecular_2024`), and
:class:`~pylimer_tools_cpp.ResistanceDistanceAnalysis` in three complementary
analyses on realistic Gaussian PDMS networks:

1. **Controlled Factor Ablation & Sensitivity Study**: One-factor-at-a-time
   perturbations around a PDMS reference network (:math:`N = 60`,
   :math:`p = 0.92`, :math:`r = 1.0`, natural loops, PDMS entanglement density
   :math:`\rho_e`) quantifying the approximate relative impact of entanglements
   (phantom, :math:`0.5\rho_e`, :math:`1.5\rho_e`, and sliding slip-links),
   intramolecular primary and secondary loops, dangling and free chains
   (conversion, stoichiometry, monofunctional chains), and strand-length
   distribution (mean :math:`N` and polydispersity :math:`\text{Đ}`).
2. **Ensemble Topology–Eigenvalue–Viscoelasticity Correlation**: A 84-network
   stratified ensemble spanning conversion, stoichiometry, strand length,
   polydispersity, entanglement density, and loop suppression, correlating
   topological descriptors with spectral quantiles, algebraic connectivity
   :math:`\lambda_2`, inverse spectral moments, and viscoelastic moduli via
   Spearman rank correlations and standardized multiple regression.
3. **Mode-Resolved Eigenvector Participation**: Projecting exact eigenvectors
   :math:`\psi_i` of defect-rich networks onto mutually exclusive topological
   atom classes (active backbone, primary loops, dangling chains, and
   free/soluble clusters) across :math:`\log_{10}\lambda` to directly map which
   defects populate which frequency bands (:math:`\omega\tau_0 \approx 2\lambda`).

.. note::
   In :class:`~pylimer_tools_cpp.NormalModeAnalyzer`, entanglements are modeled
   as static harmonic cross-chain bonds in the Rouse graph Laplacian (without
   reptation or constraint release), while :class:`~pylimer_tools_cpp.MEHPSimulator`
   resolves 3D periodic equilibrium force balance for :math:`G_{\text{eq}}`
   (supporting both fixed merged links and sliding slip-links). Total storage
   modulus is therefore reported as :math:`G'_{\text{total}}(\omega) =
   G_{\text{eq}} + G'_{\text{NMA}}(\omega)`.
"""

from pathlib import Path
import sys
from typing import Any, Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    _nma_dir = str(Path(__file__).resolve().parent)
    for _p in (_examples_dir, _nma_dir):
        if _p not in sys.path:
            sys.path.insert(0, _p)

from _example_cache import (  # noqa: E402
    format_benchmark_footnote,
    get_example_cache_path,
    load_or_compute_cache,
)
from _topology_viscoelasticity_runner import (  # noqa: E402
    run_topology_viscoelasticity_study,
)

# %%
# Load or Compute Cached Study Data
# ---------------------------------
# Precomputed multi-seed results are loaded from
# ``examples/normal_mode_analysis/data/topology_eigenvalues_viscoelasticity_cache.npz``.
# Pass ``--recompute`` (or set ``PYLIMER_RECOMPUTE_CACHE=1``) to regenerate locally.

cache_path = get_example_cache_path(
    "topology_eigenvalues_viscoelasticity_cache.npz", "normal_mode_analysis"
)
data = load_or_compute_cache(cache_path, run_topology_viscoelasticity_study)

freqs = np.asarray(data["freqs"], dtype=float)
idx_low = int(data["idx_low"])
idx_mid = int(data["idx_mid"])
idx_high = int(data["idx_high"])
factor_names = [str(x) for x in data["factor_names"]]

_FACTOR_LABELS: Dict[str, str] = {
    "baseline": "Baseline PDMS (N=60, p=0.92, r=1)",
    "no_entanglements": "No entanglements (phantom)",
    "half_entanglements": "Half entanglements (0.5x)",
    "high_entanglements": "High entanglements (1.5x)",
    "no_primary_loops": "No primary loops (p1=0)",
    "no_prim_sec_loops": "No primary or secondary loops",
    "high_conversion": "High conversion (p=0.98)",
    "low_conversion": "Low conversion (p=0.78)",
    "off_stoich_low_r": "Excess strands (r=0.80)",
    "off_stoich_high_r": "Excess crosslinker (r=1.25)",
    "monofunc_dangling": "20% monofunctional dangling",
    "short_strands": "Shorter strands (N=30)",
    "long_strands": "Longer strands (N=100)",
    "polydisperse": "Polydisperse strands (D=2.0)",
}

_FACTOR_GROUP_COLOR: Dict[str, str] = {
    "no_entanglements": "#1f77b4",
    "half_entanglements": "#6baed6",
    "high_entanglements": "#08519c",
    "sliding_entanglements": "#3182bd",
    "no_primary_loops": "#2ca02c",
    "no_prim_sec_loops": "#006d2c",
    "high_conversion": "#ff7f0e",
    "low_conversion": "#d62728",
    "off_stoich_low_r": "#e6550d",
    "off_stoich_high_r": "#fdae6b",
    "monofunc_dangling": "#a50f15",
    "short_strands": "#9467bd",
    "long_strands": "#c5b0d5",
    "polydisperse": "#6a51a3",
}

# %%
# Part 1: Quantitative Factor Decomposition for G_eq, G', and G''
# ---------------------------------------------------------------
# Each perturbation is compared directly against the PDMS reference network
# (:math:`L = 10\,\text{nm}`, :math:`N = 60`, :math:`p = 0.92`, :math:`r = 1.0`,
# :math:`\rho_e = \rho_{e,\text{PDMS}}`, natural loops, monodisperse).


def _plot_factor_sensitivity(data_dict: Any) -> None:
    """Plot 3-panel horizontal bar chart of relative changes in G_eq, G', and G''."""
    names = [str(x) for x in data_dict["factor_names"]]
    base_idx = names.index("baseline")

    g_eq = np.asarray(data_dict["fac_g_eq_mean"], dtype=float)
    g_eq_ci = np.asarray(data_dict["fac_g_eq_ci"], dtype=float)
    g_eq_slide = float(data_dict["fac_g_eq_sliding_mean"][base_idx])
    g_eq_slide_ci = float(data_dict["fac_g_eq_sliding_ci"][base_idx])

    gp_tot = np.asarray(data_dict["fac_gp_total_mean"], dtype=float)
    gp_tot_ci = np.asarray(data_dict["fac_gp_total_ci"], dtype=float)
    gpp = np.asarray(data_dict["fac_gpp_mean"], dtype=float)
    gpp_ci = np.asarray(data_dict["fac_gpp_ci"], dtype=float)

    base_geq = g_eq[base_idx]
    base_gp_low = gp_tot[base_idx, idx_low]
    base_gpp_low = gpp[base_idx, idx_low]

    plot_keys = [k for k in names if k != "baseline"]
    labels = [_FACTOR_LABELS[k] for k in plot_keys]
    colors = [_FACTOR_GROUP_COLOR[k] for k in plot_keys]

    d_geq = np.array(
        [(g_eq[names.index(k)] / base_geq - 1.0) * 100.0 for k in plot_keys]
    )
    d_geq_err = np.array(
        [g_eq_ci[names.index(k)] / base_geq * 100.0 for k in plot_keys]
    )

    d_gp = np.array(
        [
            (gp_tot[names.index(k), idx_low] / base_gp_low - 1.0) * 100.0
            for k in plot_keys
        ]
    )
    d_gp_err = np.array(
        [gp_tot_ci[names.index(k), idx_low] / base_gp_low * 100.0 for k in plot_keys]
    )

    d_gpp = np.array(
        [(gpp[names.index(k), idx_low] / base_gpp_low - 1.0) * 100.0 for k in plot_keys]
    )
    d_gpp_err = np.array(
        [gpp_ci[names.index(k), idx_low] / base_gpp_low * 100.0 for k in plot_keys]
    )

    # Append sliding slip-link row for G_eq panel (N/A for static NMA)
    labels_geq = labels + ["Sliding slip-links (MEHP)"]
    colors_geq = colors + [_FACTOR_GROUP_COLOR["sliding_entanglements"]]
    d_geq_ext = np.append(d_geq, (g_eq_slide / base_geq - 1.0) * 100.0)
    d_geq_err_ext = np.append(d_geq_err, g_eq_slide_ci / base_geq * 100.0)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 6.4), sharey=False)

    # Panel 1: G_eq
    y1 = np.arange(len(labels_geq))
    axes[0].barh(
        y1, d_geq_ext, xerr=d_geq_err_ext, color=colors_geq, alpha=0.88, capsize=2.5
    )
    axes[0].axvline(0.0, color="#222222", linewidth=1.0)
    axes[0].set_yticks(y1)
    axes[0].set_yticklabels(labels_geq, fontsize=8.5)
    axes[0].invert_yaxis()
    axes[0].set_xlabel(r"$\Delta G_{\mathrm{eq}} / G_{\mathrm{eq,base}}$ [%]")
    axes[0].set_title(
        rf"Equilibrium Modulus $G_{{\mathrm{{eq}}}}$ (base: {base_geq:.3f} MPa)"
    )
    axes[0].grid(True, axis="x", linestyle="--", alpha=0.4)

    # Panel 2: G'_total at low frequency
    y2 = np.arange(len(labels))
    axes[1].barh(y2, d_gp, xerr=d_gp_err, color=colors, alpha=0.88, capsize=2.5)
    axes[1].axvline(0.0, color="#222222", linewidth=1.0)
    axes[1].set_yticks(y2)
    axes[1].set_yticklabels([""] * len(labels))
    axes[1].invert_yaxis()
    axes[1].set_xlabel(r"$\Delta G'_{\mathrm{total}} / G'_{\mathrm{base}}$ [%]")
    axes[1].set_title(
        rf"Storage $G'_{{\mathrm{{total}}}}(\omega\tau_0=10^{{-4}})$ (base: {base_gp_low:.3f} MPa)"
    )
    axes[1].grid(True, axis="x", linestyle="--", alpha=0.4)

    # Panel 3: G'' at low frequency
    axes[2].barh(y2, d_gpp, xerr=d_gpp_err, color=colors, alpha=0.88, capsize=2.5)
    axes[2].axvline(0.0, color="#222222", linewidth=1.0)
    axes[2].set_yticks(y2)
    axes[2].set_yticklabels([""] * len(labels))
    axes[2].invert_yaxis()
    axes[2].set_xlabel(r"$\Delta G'' / G''_{\mathrm{base}}$ [%]")
    axes[2].set_title(
        rf"Loss $G''(\omega\tau_0=10^{{-4}})$ (base: {base_gpp_low:.4f} MPa)"
    )
    axes[2].grid(True, axis="x", linestyle="--", alpha=0.4)

    fig.suptitle(
        "Quantitative Sensitivity of PDMS Viscoelasticity to Topological Factors",
        fontsize=12.5,
        y=0.98,
    )
    plt.tight_layout(rect=(0.0, 0.0, 1.0, 0.95))
    plt.show()


_plot_factor_sensitivity(data)

# Print compact quantitative summary table
base_idx = factor_names.index("baseline")
base_geq = float(data["fac_g_eq_mean"][base_idx])
base_gp_low = float(data["fac_gp_total_mean"][base_idx, idx_low])
base_gpp_low = float(data["fac_gpp_mean"][base_idx, idx_low])
base_gpp_mid = float(data["fac_gpp_mean"][base_idx, idx_mid])
base_gpp_high = float(data["fac_gpp_mean"][base_idx, idx_high])

print(
    "\n=== Quantitative Factor Effects Relative to PDMS Baseline "
    f"(G_eq={base_geq:.3f} MPa, G'_low={base_gp_low:.3f} MPa, G''_low={base_gpp_low:.4f} MPa) ==="
)
print(
    f"{'Condition':<32} | {'dG_eq':>8} | {'dG_low':>8} | {'dGpp_low':>9} | "
    f"{'dGpp_mid':>9} | {'dGpp_hi':>8} | {'f_p1':>5} {'f_dg':>5} {'f_fr':>5}"
)
print("-" * 108)
for idx, key in enumerate(factor_names):
    dg_eq = (float(data["fac_g_eq_mean"][idx]) / base_geq - 1.0) * 100.0
    dgp_l = (float(data["fac_gp_total_mean"][idx, idx_low]) / base_gp_low - 1.0) * 100.0
    dgpp_l = (float(data["fac_gpp_mean"][idx, idx_low]) / base_gpp_low - 1.0) * 100.0
    dgpp_m = (float(data["fac_gpp_mean"][idx, idx_mid]) / base_gpp_mid - 1.0) * 100.0
    dgpp_h = (float(data["fac_gpp_mean"][idx, idx_high]) / base_gpp_high - 1.0) * 100.0
    print(
        f"{_FACTOR_LABELS[key]:<32} | {dg_eq:+7.1f}% | {dgp_l:+7.1f}% | "
        f"{dgpp_l:+8.1f}% | {dgpp_m:+8.1f}% | {dgpp_h:+7.1f}% | "
        f"{float(data['fac_f_prim_mean'][idx]):5.2f} "
        f"{float(data['fac_f_dangle_mean'][idx]):5.2f} "
        f"{float(data['fac_f_free_mean'][idx]):5.2f}"
    )
slide_geq = float(data["fac_g_eq_sliding_mean"][base_idx])
print(
    f"{'Sliding slip-links (MEHP)':<32} | {(slide_geq / base_geq - 1.0) * 100.0:+7.1f}% | "
    f"{'n/a':>8} | {'n/a':>9} | {'n/a':>9} | {'n/a':>8} |"
)

# %%
# Full Frequency-Dependent Moduli Spectra by Factor Group
# -------------------------------------------------------
# Inspecting the full :math:`\omega\tau_0 \in [10^{-5}, 10^{1}]` curves shows
# *where* each structural factor acts: entanglements and crosslink density lift
# the rubbery plateau and suppress intermediate-frequency loss; dangling and
# free chains inject ultra-soft dissipation at :math:`\omega\tau_0 \lesssim 10^{-2}`;
# and all curves collapse onto the same local Rouse slope at :math:`\omega\tau_0 \gtrsim 1`.


def _plot_spectra_by_group(data_dict: Any) -> None:
    """Plot 2x2 grid of G'_total(omega) and G''(omega) grouped by structural factor."""
    names = [str(x) for x in data_dict["factor_names"]]
    gp_tot = np.asarray(data_dict["fac_gp_total_mean"], dtype=float)
    gpp = np.asarray(data_dict["fac_gpp_mean"], dtype=float)

    groups: List[Tuple[str, List[Tuple[str, str, str]]]] = [
        (
            "Entanglements",
            [
                ("no_entanglements", "Phantom (0x)", "#1f77b4"),
                ("half_entanglements", "0.5x entanglements", "#6baed6"),
                ("baseline", "Baseline (1.0x)", "#000000"),
                ("high_entanglements", "1.5x entanglements", "#d62728"),
            ],
        ),
        (
            "Intramolecular Loops",
            [
                ("baseline", "Natural loops", "#000000"),
                ("no_primary_loops", "No primary loops", "#2ca02c"),
                ("no_prim_sec_loops", "No 1st/2nd loops", "#1f77b4"),
            ],
        ),
        (
            "Dangling & Free Chains",
            [
                ("high_conversion", "p = 0.98", "#2ca02c"),
                ("baseline", "Baseline (p = 0.92)", "#000000"),
                ("low_conversion", "p = 0.78", "#d62728"),
                ("off_stoich_low_r", "r = 0.80", "#ff7f0e"),
                ("monofunc_dangling", "20% monofunctional", "#9467bd"),
            ],
        ),
        (
            "Strand-Length Distribution",
            [
                ("short_strands", "N = 30", "#d62728"),
                ("baseline", "N = 60 (D = 1.0)", "#000000"),
                ("polydisperse", "N = 60 (D = 2.0)", "#ff7f0e"),
                ("long_strands", "N = 100", "#1f77b4"),
            ],
        ),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.0), sharex=True, sharey=True)
    for ax, (title, items) in zip(axes.ravel(), groups):
        for key, label, color in items:
            idx = names.index(key)
            lw = 2.1 if key == "baseline" else 1.6
            ax.loglog(freqs, gp_tot[idx], "-", color=color, linewidth=lw, label=label)
            ax.loglog(
                freqs, gpp[idx], "--", color=color, linewidth=lw * 0.85, alpha=0.85
            )
        ax.set_title(title, fontsize=10.5)
        ax.grid(True, which="both", linestyle="--", alpha=0.35)
        ax.legend(frameon=True, fontsize=8.0, loc="lower right")
        ax.set_ylim(1e-3, 12.0)

    axes[1, 0].set_xlabel(r"Reduced Frequency $\omega\tau_0$ [-]")
    axes[1, 1].set_xlabel(r"Reduced Frequency $\omega\tau_0$ [-]")
    axes[0, 0].set_ylabel(
        r"Solid: $G'_{\mathrm{total}}(\omega)$, Dashed: $G''(\omega)$ [MPa]"
    )
    axes[1, 0].set_ylabel(
        r"Solid: $G'_{\mathrm{total}}(\omega)$, Dashed: $G''(\omega)$ [MPa]"
    )
    fig.suptitle(
        "Viscoelastic Spectra Across Structural Perturbations (PDMS, Exact NMA + MEHP)",
        fontsize=12.0,
        y=0.98,
    )
    plt.tight_layout(rect=(0.0, 0.0, 1.0, 0.96))
    plt.show()


_plot_spectra_by_group(data)

# %%
# Part 2: Correlating Normal Mode Eigenvalues with Topological Properties
# -----------------------------------------------------------------------
# Across the 84-network stratified ensemble spanning :math:`p \in [0.70, 0.98]`,
# :math:`r \in [0.75, 1.30]`, :math:`\langle N \rangle \in [28, 92]`,
# :math:`\text{Đ} \in [1.0, 2.2]`, :math:`\alpha_e \in [0, 1.5]`, and loop
# suppression, we compute Spearman rank correlations between topological
# descriptors, Laplacian eigenvalue descriptors, and viscoelastic moduli,
# alongside standardized multiple regression (:math:`\beta`, :math:`R^2`) to
# disentangle independent drivers.

_TOPO_SHORT: Dict[str, str] = {
    "ent_density": r"Entanglement $\rho_e$",
    "f_prim_loop": r"Primary loops $f_{p1}$",
    "f_sec_loop": r"Secondary loops $f_{p2}$",
    "f_dangle": r"Dangling frac. $f_{\mathrm{dg}}$",
    "f_free": r"Free/sol frac. $f_{\mathrm{sol}}$",
    "f_active": r"Active 2-core $f_{\mathrm{act}}$",
    "mean_n": r"Mean length $\langle N \rangle$",
    "dispersity": r"Dispersity $\mathrm{Đ}$",
    "mean_f_eff": r"Mean xlink $\langle f_{\mathrm{eff}} \rangle$",
    "cycle_rank_density": r"Cycle rank $\xi/V$",
    "mean_res": r"Mean resistance $\bar{R}_{\mathrm{eff}}$",
}

_SPEC_SHORT: Dict[str, str] = {
    "zero_mode_frac": r"$n_0 / N$",
    "lambda_2_gel": r"$\lambda_2$ (gel)",
    "lambda_q05": r"$\lambda_{5\%}$",
    "lambda_q25": r"$\lambda_{25\%}$",
    "lambda_q50": r"$\lambda_{50\%}$",
    "lambda_q90": r"$\lambda_{90\%}$",
    "frac_slow": r"$f(\lambda<10^{-3})$",
    "frac_mid": r"$f_{\mathrm{mid}}$",
    "mean_inv_lambda": r"$\langle \lambda^{-1} \rangle$",
}

_VISCO_SHORT: Dict[str, str] = {
    "g_eq": r"$G_{\mathrm{eq}}$",
    "gp_total_low": r"$G'_{\mathrm{low}}$",
    "gp_nma_mid": r"$G'_{\mathrm{mid}}$",
    "gpp_low": r"$G''_{\mathrm{low}}$",
    "gpp_mid": r"$G''_{\mathrm{mid}}$",
    "gpp_high": r"$G''_{\mathrm{high}}$",
    "tan_delta_low": r"$\tan\delta_{\mathrm{low}}$",
}


def _plot_correlation_and_regression(data_dict: Any) -> None:
    """Plot Spearman correlation heatmap (topology vs spectral+visco) and standardized OLS betas."""
    topo_keys = [str(x) for x in data_dict["topo_keys"]]
    spec_keys = [str(x) for x in data_dict["spec_keys"]]
    visco_keys = [str(x) for x in data_dict["visco_keys"]]

    corr_ts = np.asarray(data_dict["corr_topo_spec"], dtype=float)
    corr_tv = np.asarray(data_dict["corr_topo_visco"], dtype=float)

    # Select concise, non-redundant columns for the heatmap
    sel_spec = [
        "zero_mode_frac",
        "lambda_2_gel",
        "lambda_q05",
        "lambda_q50",
        "frac_slow",
        "mean_inv_lambda",
    ]
    sel_visco = ["g_eq", "gp_total_low", "gpp_low", "gpp_mid", "tan_delta_low"]
    s_idx = [spec_keys.index(k) for k in sel_spec]
    v_idx = [visco_keys.index(k) for k in sel_visco]

    mat = np.hstack([corr_ts[:, s_idx], corr_tv[:, v_idx]])
    col_labels = [_SPEC_SHORT[k] for k in sel_spec] + [
        _VISCO_SHORT[k] for k in sel_visco
    ]
    row_labels = [_TOPO_SHORT[k] for k in topo_keys]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(15.5, 6.4), gridspec_kw={"width_ratios": [1.55, 1.0]}
    )

    im = ax1.imshow(mat, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    ax1.set_xticks(np.arange(len(col_labels)))
    ax1.set_xticklabels(col_labels, rotation=38, ha="right", fontsize=8.5)
    ax1.set_yticks(np.arange(len(row_labels)))
    ax1.set_yticklabels(row_labels, fontsize=8.8)
    ax1.axvline(len(sel_spec) - 0.5, color="#111111", linewidth=1.8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            txt_color = "white" if abs(val) > 0.58 else "#111111"
            ax1.text(
                j,
                i,
                f"{val:+.2f}",
                ha="center",
                va="center",
                fontsize=7.3,
                color=txt_color,
            )
    cbar = fig.colorbar(im, ax=ax1, fraction=0.04, pad=0.02)
    cbar.set_label(r"Spearman rank correlation $\rho$", fontsize=9.0)
    ax1.set_title(
        "Topology vs. Eigenvalue Spectrum (Left) & Viscoelastic Moduli (Right)",
        fontsize=10.2,
    )

    # Panel 2: Standardized OLS beta weights for key targets
    pred_keys = [str(x) for x in data_dict["reg_predictor_keys"]]
    target_keys = [str(x) for x in data_dict["reg_target_keys"]]
    betas = np.asarray(data_dict["reg_betas"], dtype=float)
    r2_vals = np.asarray(data_dict["reg_r2"], dtype=float)

    target_labels = {
        "g_eq": rf"$G_{{\mathrm{{eq}}}}$ ($R^2={r2_vals[0]:.2f}$)",
        "gp_total_low": rf"$G'_{{\mathrm{{low}}}}$ ($R^2={r2_vals[1]:.2f}$)",
        "gpp_low": rf"$G''_{{\mathrm{{low}}}}$ ($R^2={r2_vals[2]:.2f}$)",
        "gpp_mid": rf"$G''_{{\mathrm{{mid}}}}$ ($R^2={r2_vals[3]:.2f}$)",
        "lambda_q05": rf"$\log_{{10}}\lambda_{{5\%}}$ ($R^2={r2_vals[4]:.2f}$)",
    }
    target_colors = ["#1f77b4", "#2ca02c", "#d62728", "#ff7f0e", "#9467bd"]

    y_pos = np.arange(len(pred_keys))
    bar_h = 0.15
    for t_i, t_k in enumerate(target_keys):
        offset = (t_i - 0.5 * (len(target_keys) - 1)) * bar_h
        ax2.barh(
            y_pos + offset,
            betas[t_i],
            height=bar_h,
            color=target_colors[t_i],
            alpha=0.88,
            label=target_labels[t_k],
        )
    ax2.axvline(0.0, color="#222222", linewidth=1.0)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([_TOPO_SHORT[k] for k in pred_keys], fontsize=8.8)
    ax2.invert_yaxis()
    ax2.set_xlabel(r"Standardized Regression Coefficient $\beta$")
    ax2.set_title("Independent Factor Contributions (Standardized OLS)", fontsize=10.2)
    ax2.grid(True, axis="x", linestyle="--", alpha=0.4)
    ax2.legend(frameon=True, fontsize=7.8, loc="lower right")

    plt.tight_layout()
    plt.show()


_plot_correlation_and_regression(data)

print("\n=== Standardized Multiple Regression (Independent Topological Drivers) ===")
pred_keys_list = [str(x) for x in data["reg_predictor_keys"]]
target_keys_list = [str(x) for x in data["reg_target_keys"]]
betas_arr = np.asarray(data["reg_betas"], dtype=float)
r2_arr = np.asarray(data["reg_r2"], dtype=float)
header = f"{'Target':<14} {'R^2':>5} | " + " ".join(
    f"{k[:8]:>8}" for k in pred_keys_list
)
print(header)
print("-" * len(header))
for t_i, t_k in enumerate(target_keys_list):
    row = " ".join(f"{betas_arr[t_i, j]:+8.2f}" for j in range(len(pred_keys_list)))
    print(f"{t_k:<14} {r2_arr[t_i]:5.2f} | {row}")

# %%
# Part 3: Mode-Resolved Eigenvector Participation Across the Spectrum
# -------------------------------------------------------------------
# Computing exact eigenvectors on defect-rich entangled PDMS networks
# (:math:`N = 50`, :math:`p = 0.84`, 12% monofunctional chains) directly reveals
# which topological structures carry each eigenmode :math:`\lambda_i`.
# Dangling chains dominate the ultra-soft modes (:math:`\lambda \sim 10^{-4}\text{--}10^{-3}`),
# free chains peak at their finite-chain Rouse fundamental (:math:`\lambda \sim \pi^2 / N^2`),
# and active backbone + primary loops span the intermediate-to-high-frequency band.


def _plot_eigenvector_participation_and_scatter(data_dict: Any) -> None:
    """Plot mode-resolved structural participation vs log10(lambda) and ensemble scatter."""
    centers = np.asarray(data_dict["log_lambda_centers"], dtype=float)
    part_mean = np.asarray(data_dict["evec_part_mean"], dtype=float)
    class_fracs = np.asarray(data_dict["evec_class_fracs_mean"], dtype=float)

    valid = np.all(np.isfinite(part_mean[:4]), axis=0)
    x_lam = 10.0 ** centers[valid]
    y_act = part_mean[0, valid]
    y_p1 = part_mean[1, valid]
    y_dg = part_mean[2, valid]
    y_fr = part_mean[3, valid]
    y_ent = part_mean[4, valid]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.4))

    ax1.stackplot(
        x_lam,
        y_act,
        y_p1,
        y_dg,
        y_fr,
        labels=[
            f"Active backbone ({class_fracs[0] * 100:.0f}% atoms)",
            f"Primary loops ({class_fracs[1] * 100:.1f}% atoms)",
            f"Dangling chains ({class_fracs[2] * 100:.0f}% atoms)",
            f"Free/soluble ({class_fracs[3] * 100:.1f}% atoms)",
        ],
        colors=["#2b8cbe", "#2ca02c", "#e6550d", "#9467bd"],
        alpha=0.82,
    )
    ax1.set_xscale("log")
    ax1.set_xlim(x_lam[0], x_lam[-1])
    ax1.set_ylim(0.0, 1.0)
    ax1.set_xlabel(r"Normal Mode Eigenvalue $\lambda$")
    ax1.set_ylabel(
        r"Mean Squared Eigenvector Weight $\sum_{v \in \mathcal{S}} \psi_{i,v}^2$"
    )
    ax1.set_title("Mode Localization by Topological Class Across the Spectrum")
    ax1.grid(True, which="both", linestyle="--", alpha=0.35)

    # Secondary axis: entangled-bead participation enrichment
    ax1_r = ax1.twinx()
    enrichment = y_ent / max(class_fracs[4], 1e-6)
    ax1_r.plot(
        x_lam,
        enrichment,
        "k-o",
        markersize=3.2,
        linewidth=1.5,
        label="Entangled-bead enrichment",
    )
    ax1_r.axhline(1.0, color="#222222", linestyle=":", linewidth=1.0)
    ax1_r.set_ylabel("Entangled-Bead Enrichment (rel. to atom frac.)", color="#111111")
    ax1_r.set_ylim(0.0, max(2.2, float(np.nanmax(enrichment)) * 1.15))

    # Top frequency axis: omega*tau_0 = 2*lambda
    ax1_top = ax1.secondary_xaxis(
        "top", functions=(lambda lam: 2.0 * lam, lambda om: 0.5 * om)
    )
    ax1_top.set_xlabel(r"Corresponding Frequency $\omega\tau_0 = 2\lambda$")

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1_r.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, frameon=True, fontsize=7.6, loc="lower left")

    # Panel 2: Ensemble scatter linking slow-mode quantile lambda_5% to G''_low and G_eq
    spec_keys = [str(x) for x in data_dict["spec_keys"]]
    visco_keys = [str(x) for x in data_dict["visco_keys"]]
    ens_spec = np.asarray(data_dict["ens_spec"], dtype=float)
    ens_visco = np.asarray(data_dict["ens_visco"], dtype=float)

    lam05 = ens_spec[:, spec_keys.index("lambda_q05")]
    gpp_low = ens_visco[:, visco_keys.index("gpp_low")]
    g_eq_ens = ens_visco[:, visco_keys.index("g_eq")]

    sc = ax2.scatter(
        lam05,
        gpp_low,
        c=g_eq_ens,
        cmap="viridis",
        s=42,
        alpha=0.88,
        edgecolors="#222222",
        linewidths=0.4,
    )
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlabel(r"5th-Percentile Eigenvalue $\lambda_{5\%}$")
    ax2.set_ylabel(r"Low-Frequency Loss Modulus $G''(\omega\tau_0=10^{-4})$ [MPa]")
    ax2.set_title(r"Soft Eigenmodes ($\lambda_{5\%}$) Drive Low-Frequency Loss $G''$")
    ax2.grid(True, which="both", linestyle="--", alpha=0.35)
    cbar2 = fig.colorbar(sc, ax=ax2, pad=0.02)
    cbar2.set_label(r"Equilibrium Modulus $G_{\mathrm{eq}}$ [MPa]")

    plt.tight_layout()
    plt.show()


_plot_eigenvector_participation_and_scatter(data)

# %%
# Benchmark Hardware
# ------------------
# .. note::
#    The cached simulation results above were recorded on the hardware reported below.
print(format_benchmark_footnote(data))
