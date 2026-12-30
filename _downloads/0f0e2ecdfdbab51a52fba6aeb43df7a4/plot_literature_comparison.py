#!/usr/bin/env python
r"""
Literature Comparison
=====================

How well does the Force Balance procedure :cite:p:`bernhard_phantom_2025` predict the
shear modulus :math:`G` of real networks, and how long does it take? Here, we compare it to
145 end-linked and bottlebrush poly(dimethylsiloxane) (PDMS) networks
that were synthesized and measured over four decades
(:cite:t:`gottlieb_equilibrium_1981`, :cite:t:`oppermann_stress-strain_1987`,
:cite:t:`chambon_linear_1987`, :cite:t:`patel_elastic_1992`,
:cite:t:`sharaf_moduli_1996`, :cite:t:`larsen_elastic_2003`, :cite:t:`cai_soft_2015`,
:cite:t:`aoyama_nonlinear_2021a`),
and to 45 molecular dynamics (MD) simulations
(:cite:t:`gusev_molecular_2022`, :cite:t:`tsimouri_comparison_2024`).

No parameter is fitted to these moduli: the bead size, the entanglement density and the
entanglement sampling cutoff are the PDMS values of
:func:`~pylimer_tools.io.bead_spring_parameter_provider.get_parameters_for_polymer`.
Each network is described by what the authors report about the synthesis: the molar
masses, the cross-linker functionality :math:`f`, the stoichiometric imbalance :math:`r`,
and the soluble fraction :math:`w_{\mathrm{sol}}` or the conversion :math:`p`.

The values in ``data/pdms_modulus_literature.csv`` were compiled from the tables of the
cited publications, except for the moduli of :cite:t:`oppermann_stress-strain_1987` and
:cite:t:`chambon_linear_1987`, which were read off figures. If you use them, please cite the original publications.
"""

from pathlib import Path
import sys

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    _fb_dir = str(Path(__file__).resolve().parent)
    for _p in (_examples_dir, _fb_dir):
        if _p not in sys.path:
            sys.path.insert(0, _p)

from _example_cache import (  # noqa: E402
    format_benchmark_footnote,
    get_example_cache_path,
    load_or_compute_cache,
)
from _literature_comparison_runner import (  # noqa: E402
    StoichiometryMode,
    fingerprint_inputs,
    load_literature_data,
    predict_modulus,
    run_literature_comparison,
)
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

# %%
# Predicting One Network
# ----------------------
# ``predict_modulus`` in ``_literature_comparison_runner.py`` performs three steps:
#
# 1. generate a network with the reported composition using
#    :func:`~pylimer_tools.generate_network.prepare_structure_generation`, and link it until
#    the reported :math:`w_{\mathrm{sol}}` or :math:`p` is reached; if neither is
#    reported, until the reaction is complete,
# 2. remove the soluble fraction, if the authors extracted it before the measurement, and
# 3. sample the entanglements and solve the force balance with
#    :meth:`~pylimer_tools_cpp.MCUniverseGenerator.get_mehp_simulator`.
#
# For example, for a near-critical gel of :cite:t:`aoyama_nonlinear_2021a`, here with fewer
# strands than below:

literature = load_literature_data()
gel = literature[literature["sample"] == "Z-063"].iloc[0].to_dict()
prediction = predict_modulus(
    gel, StoichiometryMode.AS_REPORTED, seed=1, n_strands=20_000
)
print(f"Measured:  G = {1e3 * gel['g_mpa']:.2f} kPa")
print(f"Predicted: G = {1e3 * prediction.modulus:.2f} kPa")

# %%
# All other predictions are cached: three independent networks for each system, each made of
# precursor chains with :math:`2 \cdot 10^5` reactive ends.

data = load_or_compute_cache(
    get_example_cache_path("literature_comparison_cache.npz", "force_balance"),
    run_literature_comparison,
)
if data["input_fingerprint"] != fingerprint_inputs(literature):
    raise RuntimeError("The cache does not match the table, run with --recompute.")

is_rescaled = literature["r_optimal"].notna()
is_md = literature["method"] == "molecular_dynamics"


def select_mode(name: str) -> np.ndarray:
    """Get the mean of a result, with the rescaled :math:`r` where applicable."""
    as_reported, rescaled = data[name].mean(axis=-1)
    return np.where(is_rescaled, rescaled, as_reported)


GROUPS = ["Experiment, as reported", r"Experiment, $r$ rescaled", "Molecular dynamics"]
literature["group"] = np.select([is_md, is_rescaled], [GROUPS[2], GROUPS[1]], GROUPS[0])
literature["g_as_reported"] = data["modulus"].mean(axis=-1)[0]
literature["g_predicted"] = select_mode("modulus")
literature["error"] = 100 * (literature["g_predicted"] / literature["g_mpa"] - 1).abs()

# %%
# Predicted vs. Measured Modulus
# ------------------------------
# Three of the publications (:cite:t:`chambon_linear_1987`, :cite:t:`patel_elastic_1992`,
# :cite:t:`larsen_elastic_2003`) found the highest modulus at a substantial excess of
# cross-linker, :math:`r_{\mathrm{opt}} \approx 1.3` to :math:`2.1`, instead of at
# :math:`r = 1`. Side reactions and steric hindrance were suggested as reasons, neither of
# which is part of the simulation. For these, we follow :cite:t:`larsen_elastic_2003` and
# simulate :math:`r / r_{\mathrm{opt}}` at complete conversion. This uses knowledge from the
# measurements, which is why these systems are shown separately.
#
# The dark band marks a deviation of 10 %, the light one a factor of 2.

STYLES = [
    {"color": "#257de0", "marker": "o"},
    {"color": "#f47230", "marker": "s"},
    {"color": "#00b894", "marker": "^"},
]
OUTLINE = {"edgecolor": "white", "linewidth": 0.7, "zorder": 3}
GROUP_STYLES = dict(zip(GROUPS, STYLES))
LIMITS = np.array([2e-4, 2.0])


def draw_parity(ax: plt.Axes) -> None:
    """Draw the line of perfect agreement and set up the logarithmic axes."""
    ax.fill_between(LIMITS, LIMITS / 2, LIMITS * 2, color="#f3f3f1", zorder=0)
    ax.fill_between(LIMITS, LIMITS * 0.9, LIMITS * 1.1, color="#dcdcd8", zorder=0)
    ax.plot(LIMITS, LIMITS, color="#8a8a85", linestyle="--", linewidth=1, zorder=1)
    ax.set(xscale="log", yscale="log", xlim=LIMITS, ylim=LIMITS, aspect="equal")


fig, ax = plt.subplots(figsize=(6.4, 6))
draw_parity(ax)
for group, style in GROUP_STYLES.items():
    subset = literature[literature["group"] == group]
    ax.scatter(
        subset["g_mpa"],
        subset["g_predicted"],
        s=45,
        **style,
        **OUTLINE,
        label=f"{group} ({len(subset)})",
    )
ax.set_xlabel(r"Literature $G$ [MPa]")
ax.set_ylabel(r"Force Balance $G$ [MPa]")
ax.legend(loc="upper left")
fig.tight_layout()
plt.show()

# %%
# The deviations, per group:


def summarize(rows: pd.DataFrame) -> pd.Series:
    """Compute the deviation of the predicted from the literature modulus."""
    ratio = rows["g_predicted"] / rows["g_mpa"]
    return pd.Series(
        {
            "networks": len(rows),
            "median error [%]": rows["error"].median(),
            "mean error [%]": rows["error"].mean(),
            "median ratio": ratio.median(),
            "within factor 2 [%]": 100 * ratio.between(0.5, 2).mean(),
        }
    )


print(
    literature.groupby("group", sort=False)[["g_predicted", "g_mpa", "error"]]
    .apply(summarize)
    .round(2)
    .to_string()
)

# %%
# Deviations per Publication
# --------------------------
# Each panel highlights the networks of one publication, in the colors from above.

SOURCE_LABELS = {
    "gottlieb_equilibrium_1981": "Gottlieb et al. (1981)",
    "oppermann_stress-strain_1987": "Oppermann & Rennar (1987)",
    "chambon_linear_1987": "Chambon & Winter (1987)",
    "patel_elastic_1992": "Patel et al. (1992)",
    "sharaf_moduli_1996": "Sharaf et al. (1996)",
    "larsen_elastic_2003": "Larsen et al. (2003)",
    "cai_soft_2015": "Cai et al. (2015)",
    "aoyama_nonlinear_2021a": "Aoyama et al. (2021)",
    "gusev_molecular_2022": "Gusev & Schwarz (2022), MD",
    "tsimouri_comparison_2024": "Tsimouri et al. (2024), MD",
}

fig, axes = plt.subplots(3, 4, figsize=(11, 8.6), sharex=True, sharey=True)
for ax, source in zip(axes.flat, literature["source"].unique(), strict=False):
    draw_parity(ax)
    ax.scatter(literature["g_mpa"], literature["g_predicted"], s=6, color="#c4c4bf")
    subset = literature[literature["source"] == source]
    ax.scatter(
        subset["g_mpa"],
        subset["g_predicted"],
        s=32,
        **GROUP_STYLES[subset["group"].iloc[0]],
        **OUTLINE,
    )
    ax.set_title(SOURCE_LABELS[source], fontsize=9.5)
    ax.text(
        0.05,
        0.94,
        f"n = {len(subset)}\nmedian error {subset['error'].median():.0f} %",
        transform=ax.transAxes,
        va="top",
        fontsize=8.5,
    )
for ax in axes[-1, 2:]:
    ax.set_axis_off()
for ax in axes[1, 2:]:
    ax.tick_params(labelbottom=True)
fig.supxlabel(r"Literature $G$ [MPa]")
fig.supylabel(r"Force Balance $G$ [MPa]")
fig.tight_layout()
plt.show()

# %%
# The agreement with MD, where the network structure is known exactly, is much better than with
# experiments. The largest deviations are:
#
# - :cite:t:`oppermann_stress-strain_1987` and :cite:t:`sharaf_moduli_1996`: single networks
#   are measured to be much softer than others with a very similar composition.
# - :cite:t:`larsen_elastic_2003`: most moduli are overestimated by 30 % to 90 %, one by a
#   factor of 2.2, even with the rescaled :math:`r`.
# - :cite:t:`cai_soft_2015`: bottlebrush networks. As the authors propose, we let 2.56 % of the
#   side chains be bifunctional. We also disable primary loops, since the short side chains
#   hardly reach back to their own backbone. The softest network, made without any
#   cross-linking chains, is underestimated by a factor of 3.

# %%
# Effect of Rescaling the Stoichiometric Imbalance
# ------------------------------------------------
# For the three publications with :math:`r_{\mathrm{opt}} > 1`, the choice matters. Taking the
# reported :math:`r` and :math:`w_{\mathrm{sol}}` literally gives the left panel.

fig, axes = plt.subplots(1, 2, figsize=(10, 5.2), sharex=True, sharey=True)
panels = {
    r"$r$ as reported": "g_as_reported",
    r"$r / r_{\mathrm{opt}}$": "g_predicted",
}
rescaled_sources = literature.loc[is_rescaled, "source"].unique()
for ax, (title, column) in zip(axes, panels.items()):
    draw_parity(ax)
    for source, style in zip(rescaled_sources, STYLES):
        subset = literature[literature["source"] == source]
        ax.scatter(
            subset["g_mpa"],
            subset[column],
            s=45,
            **style,
            **OUTLINE,
            label=SOURCE_LABELS[source],
        )
    n_outside = int((literature.loc[is_rescaled, column] < LIMITS[0]).sum())
    if n_outside > 0:
        ax.text(
            0.97,
            0.03,
            f"{n_outside} network(s) below the axis",
            transform=ax.transAxes,
            ha="right",
            fontsize=9,
        )
    ax.set_title(title)
    ax.set_xlabel(r"Literature $G$ [MPa]")
axes[0].set_ylabel(r"Force Balance $G$ [MPa]")
axes[0].legend(loc="upper left")
fig.tight_layout()
plt.show()

# %%
# Without rescaling, the excess of cross-linker leaves many of the networks of
# :cite:t:`patel_elastic_1992` poorly connected in the simulation. One of them does not even
# percolate, i.e., its predicted modulus is zero, which a logarithmic axis cannot show. The trend
# of :cite:t:`larsen_elastic_2003` is only reproduced with the rescaled :math:`r`.

# %%
# Timings
# -------
# Each point is the mean wall time for one network of the first figure, on a single thread.
# The force balance includes the sampling of the entanglements.

n_beads = select_mode("n_beads")
seconds = {
    "Force balance": select_mode("seconds_force_balance"),
    "Network generation": select_mode("seconds_generation"),
}

fig, ax = plt.subplots(figsize=(7, 4.6))
for (label, values), style in zip(seconds.items(), STYLES):
    ax.scatter(n_beads, values, s=36, **style, **OUTLINE, label=label)
ax.set(xscale="log", yscale="log", xlabel="Number of beads", ylabel="Wall time [s]")
ax.grid(True, color="#e6e6e2", linewidth=0.7)
ax.set_axisbelow(True)
ax.legend()
fig.tight_layout()
plt.show()

total = sum(seconds.values())
print(f"Networks have {n_beads.min():.1e} to {n_beads.max():.1e} beads.")
print(
    f"Generation + force balance: median {np.median(total):.1f} s, "
    f"90 % below {np.quantile(total, 0.9):.1f} s, maximum {total.max():.0f} s"
)
print(f"One network of each of the {len(total)} systems: {total.sum() / 60:.0f} min")
print(f"{int(data['n_workers'])} networks were computed at the same time.")
print(format_benchmark_footnote(data))

# %%
# The time for the force balance is roughly proportional to the number of beads. The time for the
# generation depends on the target instead: linking until a given :math:`w_{\mathrm{sol}}` is
# reached takes longer than linking to a given conversion, most of all for the
# bottlebrush networks.
#
# To recompute the predictions, run ``data/_recompute_caches.py --literature-comparison-only``.
