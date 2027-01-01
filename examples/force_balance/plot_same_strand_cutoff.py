r"""
Same-Strand Cut-Off
===================

Entanglements are sampled as pairs of beads that are close in space. The beads closest
to any given bead, however, are its own neighbours along the strand. The parameter
``same_strand_cutoff``, e.g., of
:meth:`~pylimer_tools_cpp.MCUniverseGenerator.sample_entanglements`, excludes them: two
beads of the same strand can only be entangled if at least this many bonds lie between
them (default: 3). Pairs on two different strands are not affected.

This example investigates, for end-linked PDMS networks,

1. how many of the sampled entanglements connect a strand with itself,
2. how they affect the equilibrium modulus :math:`G_{\mathrm{eq}}` predicted by the
   Force Balance (:cite:t:`bernhard_phantom_2025`),
3. from which contour separation on they act like entanglements between two strands, and
4. at which frequencies they affect :math:`G'` and :math:`G''`.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    _fb_dir = str(Path(__file__).resolve().parent)
    for _p in (_examples_dir, _fb_dir):
        if _p not in sys.path:
            sys.path.insert(0, _p)

from _example_cache import (  # noqa: E402
    compute_ensemble_statistics,
    get_example_cache_path,
    load_or_compute_cache,
)
from _same_strand_cutoff_runner import (  # noqa: E402
    generate_network,
    get_contour_separations,
    load_pdms_params,
    predict_contacts_per_bead,
    predict_inter_strand_contacts,
    predict_same_strand_fraction,
    run_same_strand_cutoff_study,
)

# %%
# Using the Cut-Off
# -----------------
# The separation is counted in bonds. Hence, 0 and 1 are equivalent, and a value above
# the number of beads per strand excludes all pairs on the same strand. In a primary
# loop, the shorter way around the loop counts.

pdms = load_pdms_params()
generator, volume = generate_network(
    strand_length=50, n_strands=700, seed=42, pdms=pdms
)

for cutoff in (0.0, 3.0, 51.0):
    entanglements = generator.sample_entanglements(
        nr_of_entanglements_to_sample=round(pdms.entanglement_density * volume),
        upper_cutoff=pdms.sampling_cutoff,
        same_strand_cutoff=cutoff,
        seed="demo",
    )
    separations = get_contour_separations(
        entanglements, generator.get_crosslinker_universe()
    )
    simulator = generator.get_mehp_simulator(entanglements)
    simulator.run()
    modulus = (
        pdms.gamma_conversion / volume * sum(simulator.get_gamma_factors(pdms.r02))
    )
    print(
        f"same_strand_cutoff={cutoff:4.1f}: {len(entanglements)} entanglements, "
        f"{np.sum(separations > 0)} on the same strand, G_eq = {modulus:.3f} MPa"
    )

# %%
# The figures show the mean of 12 networks for each strand length :math:`N`, with a
# conversion of 95 %. The number of entanglements to sample follows from the entanglement
# density of PDMS, independent of the cut-off. Those on elastically inactive strands are
# omitted, except for the statistics in the first figure. Error bars and bands are 95 % confidence
# intervals.

data = load_or_compute_cache(
    get_example_cache_path("same_strand_cutoff_cache.npz", "force_balance"),
    run_same_strand_cutoff_study,
)
strand_lengths = [int(n) for n in data["strand_lengths"]]
cutoffs = data["cutoffs"]
DEFAULT_CUTOFF = 3.0
# ordered quantities are shown from light to dark
SHADES = ("#84b9f3", "#257de0", "#0e3d7e")
LENGTH_COLORS = dict(zip(strand_lengths, SHADES))
MARKERS = dict(zip(strand_lengths, ("o", "s", "^")))


def style_axis(ax: plt.Axes, xlabel: str, ylabel: str, title: str) -> None:
    """Apply the common labels and grid."""
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, color="#e7e7e7", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)


def mark_default(ax: plt.Axes) -> None:
    """Mark the default value of the cut-off."""
    ax.axvline(
        DEFAULT_CUTOFF, color="#666666", linestyle=":", label="default cut-off (3)"
    )


# %%
# How Many Entanglements Are on the Same Strand?
# ----------------------------------------------
# Two beads of a Gaussian strand, :math:`m` bonds apart, are within the sampling cut-off
# :math:`r_c` of each other with the probability
#
# .. math::
#
#    P(m) = \mathrm{erf}(a) - \frac{2 a}{\sqrt{\pi}} e^{-a^2},
#    \quad a = \frac{r_c}{\sqrt{2 m \langle b^2 \rangle / 3}},
#
# which is close to 1 for the nearest neighbours, and decays as :math:`m^{-3/2}`. A bead
# has :math:`2 (1 - m/N) P(m)` such neighbours on its own strand, and
# :math:`\frac{4}{3} \pi r_c^3 \rho` beads of other strands around it. The sampled pairs
# (symbols) follow this estimate (lines).
#
# Since the decay is slow, the fraction of same-strand pairs beyond a separation
# :math:`m` only decreases as :math:`m^{-1/2}` for long strands. The default excludes the
# most frequent separations, but for :math:`N = 200`, 12 % of all entanglements still
# connect a strand with itself, compared to 14 % without a cut-off.

fig, (ax_pdf, ax_fraction) = plt.subplots(1, 2, figsize=(11, 4.4))

n_long = strand_lengths[-1]
histogram = data[f"separation_histogram_{n_long}"].mean(axis=0)
m = np.arange(1, n_long)
contacts = predict_contacts_per_bead(m, n_long, pdms)
bin_edges = np.unique(np.geomspace(1, n_long, 22).astype(int))
binned = [
    (np.sqrt(low * (high - 1)), histogram[low:high].mean())
    for low, high in zip(bin_edges[:-1], bin_edges[1:])
]
ax_pdf.loglog(
    *np.transpose(binned),
    MARKERS[n_long],
    color=LENGTH_COLORS[n_long],
    label=f"sampled, N = {n_long}",
)
ax_pdf.loglog(
    m,
    contacts / (contacts.sum() + predict_inter_strand_contacts(pdms)),
    color=LENGTH_COLORS[n_long],
    label="Gaussian strand",
)
mark_default(ax_pdf)
ax_pdf.set_ylim(1e-5, 3e-2)
ax_pdf.legend(frameon=False)
style_axis(
    ax_pdf,
    "Contour separation $m$ [bonds]",
    "Fraction of all pairs",
    "Separation of same-strand pairs (no cut-off)",
)

finite = np.isfinite(cutoffs)
fine_cutoffs = np.arange(1, 101)
for n in strand_lengths:
    stats = compute_ensemble_statistics(data[f"same_strand_fraction_{n}"], axis=0)
    ax_fraction.errorbar(
        cutoffs[finite],
        100 * stats["mean"][finite],
        100 * stats["ci"][finite],
        fmt=MARKERS[n],
        color=LENGTH_COLORS[n],
        label=f"N = {n}",
    )
    ax_fraction.plot(
        fine_cutoffs,
        [100 * predict_same_strand_fraction(c, n, pdms) for c in fine_cutoffs],
        color=LENGTH_COLORS[n],
    )
mark_default(ax_fraction)
ax_fraction.set_xscale("log")
ax_fraction.legend(frameon=False)
style_axis(
    ax_fraction,
    "same_strand_cutoff [bonds]",
    "Same-strand pairs [%]",
    "Remaining same-strand pairs",
)
plt.tight_layout()
plt.show()

# %%
# Effect on the Equilibrium Modulus
# ---------------------------------
# The number of entanglements is fixed. Each pair on the same strand therefore takes the
# place of one that connects two strands, and the modulus is lower than with the same
# number of entanglements between different strands only (left). Longer strands are
# affected more: they have more same-strand pairs, and entanglements contribute a larger
# part of their modulus.
#
# Same-strand pairs are not entirely without effect, though. Removing them from the
# sample, without replacement, decreases the modulus further (right). The distance
# between the curve without them and 1 is the effect of the missing entanglements between
# strands, and the distance between both curves is the contribution of the same-strand
# pairs themselves. It is positive, since an additional connection can only increase the
# energy of the network: if a strand is attached to itself, the loop in between is
# short-circuited, and the remaining, shorter contour has to span the same distance.

fig, (ax_length, ax_split) = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)


def plot_relative_modulus(
    ax: plt.Axes, key: str, n: int, color: str, marker: str, label: str
) -> None:
    """Plot the modulus relative to that without same-strand pairs, per network."""
    relative = data[f"{key}_{n}"] / data[f"g_links_{n}"][:, -1:]
    stats = compute_ensemble_statistics(relative, axis=0)
    ax.errorbar(
        cutoffs[finite],
        stats["mean"][finite],
        stats["ci"][finite],
        fmt=f"{marker}-",
        color=color,
        capsize=2,
        label=label,
    )


for n in strand_lengths:
    plot_relative_modulus(
        ax_length, "g_links", n, LENGTH_COLORS[n], MARKERS[n], f"N = {n}"
    )
plot_relative_modulus(
    ax_split, "g_links", n_long, LENGTH_COLORS[n_long], "^", "all sampled pairs"
)
plot_relative_modulus(
    ax_split,
    "g_links_without_same_strand",
    n_long,
    "#f47230",
    "v",
    "same-strand pairs removed",
)
for ax, title in (
    (ax_length, "Different strand lengths"),
    (ax_split, f"Two contributions, N = {n_long}"),
):
    mark_default(ax)
    ax.axhline(1.0, color="#666666", linewidth=1)
    ax.set_xscale("log")
    ax.legend(frameon=False, loc="lower right")
    style_axis(
        ax,
        "same_strand_cutoff [bonds]",
        r"$G_{\mathrm{eq}}$ / $G_{\mathrm{eq}}$(no same-strand pairs)",
        title,
    )
plt.tight_layout()
plt.show()

# %%
# The relative change is practically the same whether the entanglements are represented by
# links (``EntanglementMode.MERGED_LINKS``) or by springs (``EntanglementMode.SPRING``):

rows = []
for n in strand_lengths:
    for cutoff in (1.0, DEFAULT_CUTOFF, 10.0, np.inf):
        i = list(cutoffs).index(cutoff)
        g_links, g_springs = data[f"g_links_{n}"], data[f"g_springs_{n}"]
        rows.append(
            {
                "N": n,
                "Cut-off": cutoff,
                "Same-strand [%]": 100 * data[f"same_strand_fraction_{n}"][:, i].mean(),
                "G_eq [MPa]": g_links[:, i].mean(),
                "Links, relative": (g_links[:, i] / g_links[:, -1]).mean(),
                "Springs, relative": (g_springs[:, i] / g_springs[:, -1]).mean(),
            }
        )
print(pd.DataFrame(rows).round(3).to_string(index=False))

# %%
# When Does a Same-Strand Pair Act Like an Entanglement?
# ------------------------------------------------------
# To find out which pairs should be excluded, we remove only those within a range of
# separations from a sample without cut-off, and compare the decrease of the modulus per
# pair to that for randomly chosen pairs on different strands. An efficiency of 1 means
# that the pair contributes as much as an entanglement between two strands.
#
# Directly bonded beads reach 2 to 3 %, i.e., such entanglements are practically wasted.
# The efficiency then increases gradually with the separation. There is no sharp
# transition, but the scale is set by the mean distance between two entangled beads along
# a strand (dashed line): only if the loop is longer, it is typically entangled with other
# strands itself. It cannot collapse then, and carries stress like any other part of the
# network.

fig, ax = plt.subplots(figsize=(9, 4.4))
edges = data["separation_edges"]
centers = np.sqrt(edges[:-1] * (edges[1:] - 1))
for n in strand_lengths:
    # the last bins do not exist for short strands
    reached = edges[1:] - 1 < n
    stats = compute_ensemble_statistics(data[f"efficiency_{n}"][:, reached], axis=0)
    ax.errorbar(
        centers[reached],
        stats["mean"],
        stats["ci"],
        fmt=f"{MARKERS[n]}-",
        color=LENGTH_COLORS[n],
        capsize=2,
        label=f"N = {n}",
    )
mark_default(ax)
entanglement_spacing = pdms.bead_density / (2.0 * pdms.entanglement_density)
ax.axvline(
    entanglement_spacing,
    color="#666666",
    linestyle="--",
    label=f"mean entanglement spacing ({entanglement_spacing:.0f})",
)
ax.axhline(1.0, color="#666666", linewidth=1)
ax.set_xscale("log")
ax.set_ylim(0, 1.05)
ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
style_axis(
    ax,
    "Contour separation $m$ [bonds]",
    "Efficiency relative to inter-strand pair",
    "Contribution per same-strand pair",
)
plt.tight_layout()
plt.show()

# %%
# Effect on :math:`G'` and :math:`G''`
# ------------------------------------
# The :class:`~pylimer_tools_cpp.NormalModeAnalyzer` gives the frequency-dependent part of
# the moduli, with the entanglements as additional bonds. Together with
# :math:`G_{\mathrm{eq}}` from the Force Balance, the storage modulus is
# :math:`G'(\omega) = G_{\mathrm{eq}} + G'_{\mathrm{NMA}}(\omega)`.
#
# The cut-off matters mainly for the rubbery plateau, where :math:`G'` is dominated by
# :math:`G_{\mathrm{eq}}`. At high frequencies, the modulus reflects the motion of a few
# beads, irrespective of what they are connected to. At low frequencies, :math:`G''`
# changes in the opposite direction: with fewer connections between the strands, the
# network relaxes more slowly and dissipates more. The effects therefore add up in the
# loss factor :math:`\tan \delta = G'' / G'`.

frequencies = data["frequencies"]
n_spectrum = int(data["spectrum_strand_length"])
# axes: networks, cut-offs, (G', G''), frequencies
spectrum = data[f"spectrum_{n_spectrum}"]

fig, (ax_moduli, ax_storage, ax_loss) = plt.subplots(1, 3, figsize=(14, 4.4))
for i, (name, linestyle) in enumerate((("$G'$", "-"), ("$G''$", "--"))):
    ax_moduli.loglog(
        frequencies,
        spectrum[:, -1, i].mean(axis=0),
        linestyle,
        color="#191919",
        label=name,
    )
style_axis(
    ax_moduli,
    r"Frequency $\omega \tau_0$",
    "Modulus [MPa]",
    f"No same-strand pairs, N = {n_spectrum}",
)
ax_moduli.legend(frameon=False)

for i, (ax, name) in enumerate(((ax_storage, "G'"), (ax_loss, "G''"))):
    relative = spectrum[:, :-1, i] / spectrum[:, -1:, i]
    stats = compute_ensemble_statistics(relative, axis=0)
    for k, color in enumerate(SHADES):
        ax.semilogx(
            frequencies,
            stats["mean"][k],
            color=color,
            linewidth=2,
            label=f"{data['spectrum_cutoffs'][k]:.0f}",
        )
        ax.fill_between(
            frequencies,
            stats["ci_lower"][k],
            stats["ci_upper"][k],
            color=color,
            alpha=0.15,
            linewidth=0,
        )
    ax.axhline(1.0, color="#666666", linewidth=1)
    ax.set_ylim(0.91, 1.06)
    ax.legend(frameon=False, title="same_strand_cutoff", loc="lower right")
    style_axis(
        ax,
        r"Frequency $\omega \tau_0$",
        f"${name}$ / ${name}$(no same-strand pairs)",
        f"Relative change of ${name}$",
    )
plt.tight_layout()
plt.show()

# %%
# Conclusions
# -----------
# - The default of 3 excludes the pairs that are certainly no entanglements, i.e., those
#   which contribute, for :math:`N \ge 50`, less than about 5 % of an entanglement between
#   two strands. It does not exclude all pairs with a low efficiency: :math:`G_{\mathrm{eq}}` is still 5 %
#   (:math:`N = 50`) to 9 % (:math:`N = 200`) lower than without same-strand pairs.
# - Larger values, up to the mean entanglement spacing, exclude more inefficient pairs.
#   Much larger ones also exclude pairs that act like proper entanglements, but there are
#   so few of them that the modulus hardly changes anymore.
# - The cut-off is closely related to the entanglement density, since it decides how many
#   of the sampled pairs are effective. Use the same value when comparing moduli, and when
#   fitting the entanglement density to a measured modulus.
# - It is counted in bonds of the bead-spring model, not in units of length. If you change
#   the coarse-graining, rescale it with the number of beads per strand.
