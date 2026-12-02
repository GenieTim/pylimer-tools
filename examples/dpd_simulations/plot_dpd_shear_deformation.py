#!/usr/bin/env python
r"""
DPD Simple Shear & Triclinic Deformation Rheology
=================================================

This example demonstrates simple shear and combined triclinic box deformations
with :class:`~pylimer_tools_cpp.DPDSimulator` using exact Voronoi minimum-image
PBC and LLL-reduced neighbour lists:

1. **Simple Shear Relaxation beyond** :math:`\gamma = 0.5`: Ramping melts and
   :math:`f=4` networks (with and without slip-springs) to :math:`\gamma = 1.0`
   (where the tilt equals the full box width :math:`L`) and tracking
   :math:`G_{\text{shear}}(t) = \sigma_{xy}(t) / \gamma`.
2. **Normal Stress Difference & Combined Triclinic Shear**: Measuring the
   shear-induced Poynting normal stress difference :math:`N_1(t) = \sigma_{xx} - \sigma_{yy}`
   and simultaneous :math:`(xy, xz)` triclinic shear stresses.
3. **Cross-Validation with Uniaxial DPD & MEHP**: Comparing the late-time DPD
   simple-shear plateau modulus against uniaxial DPD and equilibrium MEHP.
"""

from __future__ import annotations

import os
from pathlib import Path
import sys
import tempfile

import matplotlib.pyplot as plt
import numpy as np

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    _dpd_dir = str(Path(__file__).resolve().parent)
    for _p in (_examples_dir, _dpd_dir):
        if _p not in sys.path:
            sys.path.insert(0, _p)

from _dpd_shear_runner import ShearCondition, run_dpd_shear_study  # noqa: E402
from _example_cache import (  # noqa: E402
    format_benchmark_footnote,
    get_example_cache_path,
    load_or_compute_cache,
)
from pylimer_tools.io.read_lammps_output_file import read_data_file  # noqa: E402
import pylimer_tools_cpp as pt  # noqa: E402

# %%
# Live API Walkthrough: Triclinic Box Deformation & LAMMPS I/O Round-Trip
# -----------------------------------------------------------------------
# Build a compact f=4 network, ramp to simple shear :math:`\gamma = 1.0 > 0.5`,
# validate the LLL-reduced neighbour list, and round-trip the sheared snapshot
# through LAMMPS triclinic ``xy xz yz`` data-file I/O.

_b2_demo = 3.0 / 2.0
_n_xlinks = 16
_n_strands = 32
_n_beads = _n_xlinks + _n_strands * 15
_box_l = (_n_beads / 3.0) ** (1.0 / 3.0)

_gen = pt.MCUniverseGenerator(_box_l, _box_l, _box_l)
_gen.set_seed(99)
_gen.config_nr_of_mc_steps(0)
_gen.set_bead_distance(float(np.sqrt(_b2_demo)))
_gen.set_mean_squared_bead_distance(_b2_demo)
_gen.add_crosslinkers(_n_xlinks, 4, crosslinker_type=2)
_gen.add_strands(_n_strands, [15] * _n_strands, strand_atom_type=1)
_gen.link_strands_to_conversion(0.95)
_u_demo = _gen.get_universe()

_dpd_demo = pt.DPDSimulator(_u_demo, crosslinker_type=2, seed="shear_demo")
_dpd_demo.assume_box_large_enough()
_dpd_demo.config_spring_constant(2.0)
_dpd_demo.run_simulation(n_steps=100, dt=0.05, with_MC=False)

_target_tri = _u_demo.get_box().deformed_by(
    pt.Box.simple_shear_deformation_gradient(1.0, pt.ShearPlane.XY)
    @ pt.Box.simple_shear_deformation_gradient(0.4, pt.ShearPlane.XZ)
)
_dpd_demo.config_box_deformation(_target_tri)
_dpd_demo.run_simulation(n_steps=80, dt=0.05, with_MC=False)
_dpd_demo.validate_state()
_dpd_demo.validate_neighbour_list(1.0)

_u_sheared = _dpd_demo.get_universe(with_slipsprings=False)
with tempfile.TemporaryDirectory() as _tmpdir:
    _data_path = os.path.join(_tmpdir, "sheared_network.structure.out")
    _writer = pt.DataFileWriter(_u_sheared)
    _writer.config_move_into_box(True)
    _writer.write_to_file(_data_path)
    _u_reloaded = read_data_file(_data_path)

assert np.allclose(
    _u_reloaded.get_box().get_cell_matrix(),
    _u_sheared.get_box().get_cell_matrix(),
    atol=1e-12,
)
assert np.allclose(
    [
        _u_reloaded.get_box().get_low_x(),
        _u_reloaded.get_box().get_low_y(),
        _u_reloaded.get_box().get_low_z(),
    ],
    [
        _u_sheared.get_box().get_low_x(),
        _u_sheared.get_box().get_low_y(),
        _u_sheared.get_box().get_low_z(),
    ],
    atol=1e-12,
)
print(f"Sheared triclinic box: {_u_reloaded.get_box()}")
print("LAMMPS triclinic data-file round-trip succeeded.")

# %%
# Load Multi-Seed DPD Shear Ensemble Study
# ----------------------------------------
cache_path = get_example_cache_path(
    "dpd_shear_deformation_cache.npz", "dpd_simulations"
)
data = load_or_compute_cache(cache_path, run_dpd_shear_study)
n_repeats = int(data["n_repeats"])
t_c = np.asarray(data["t_c"], dtype=float)
footnote = format_benchmark_footnote(data)

# %%
# Plot Shear Stress Relaxation, Poynting N1, & Modulus Cross-Validation
# ---------------------------------------------------------------------

fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8))

cond_meta = [
    (ShearCondition.MELT_NO_SS, "Melt (no SS)", "#999999", "--"),
    (ShearCondition.MELT_SS, "Melt + SS (MC=True)", "#1b9e77", "-"),
    (ShearCondition.NET_NO_SS, "Network (no SS)", "#7570b3", "--"),
    (ShearCondition.NET_SS_LOCKED, "Network + SS (locked)", "#d95f02", "-"),
]

# Panel 1: Simple shear stress relaxation G_shear(t) at gamma = 1.0
ax1 = axes[0]
for cond, label, color, ls in cond_meta:
    p = cond.value
    mean = np.asarray(data[f"{p}_g_shear_bin_mean"], dtype=float)
    ci = np.asarray(data[f"{p}_g_shear_bin_ci"], dtype=float)
    ax1.plot(t_c, mean, linestyle=ls, color=color, linewidth=2.0, label=label)
    ax1.fill_between(t_c, mean - ci, mean + ci, color=color, alpha=0.16)

ax1.set_xscale("log")
ax1.set_xlabel(r"Hold time $t$ [$\tau_{\mathrm{DPD}}$]")
ax1.set_ylabel(r"Shear modulus $G_{\mathrm{shear}}(t) = \sigma_{xy}(t) / \gamma$")
ax1.set_title(
    rf"Simple Shear Relaxation ($\gamma = {float(data['gamma_shear']):.1f} > 0.5$)"
)
ax1.grid(True, which="both", alpha=0.25)
ax1.legend(fontsize=8)

# Panel 2: Poynting normal stress N1(t) and combined XY+XZ triclinic shear
ax2 = axes[1]
for cond, label, color, ls in cond_meta[1:]:
    p = cond.value
    n1_m = np.asarray(data[f"{p}_n1_bin_mean"], dtype=float)
    n1_ci = np.asarray(data[f"{p}_n1_bin_ci"], dtype=float)
    ax2.plot(
        t_c, n1_m, linestyle=ls, color=color, linewidth=1.9, label=f"{label}: $N_1$"
    )
    ax2.fill_between(t_c, n1_m - n1_ci, n1_m + n1_ci, color=color, alpha=0.14)

net_p = ShearCondition.NET_SS_LOCKED.value
ax2.plot(
    t_c,
    data[f"{net_p}_tri_xz_bin_mean"],
    linestyle=":",
    color="#e7298a",
    linewidth=2.0,
    label=rf"Net+SS triclinic $\sigma_{{xz}}$ ($\gamma_{{xz}}={float(data['gamma_tri_xz']):.2f}$)",
)
ax2.set_xscale("log")
ax2.set_xlabel(r"Hold time $t$ [$\tau_{\mathrm{DPD}}$]")
ax2.set_ylabel(r"Cauchy stress [$k_B T / r_c^3$]")
ax2.set_title(r"Normal Stress $N_1(t)$ & Combined $xy+xz$ Triclinic Shear")
ax2.grid(True, which="both", alpha=0.25)
ax2.legend(fontsize=8)

# Panel 3: Cross-validation of late-time plateau moduli across methods
ax3 = axes[2]
net_labels = ["Network\n(no SS)", "Network + SS\n(locked)"]
net_conds = [ShearCondition.NET_NO_SS.value, ShearCondition.NET_SS_LOCKED.value]
x_pos = np.arange(len(net_conds))
w = 0.25

for offset, metric, mlabel, color in (
    (-w, "g_shear_late", r"DPD simple shear ($\gamma=1.0$)", "#d95f02"),
    (0.0, "g_uni_late", r"DPD uniaxial ($\lambda=1.4$)", "#1b9e77"),
    (w, "g_mehp", r"MEHP equilibrium ($\Gamma$)", "#7570b3"),
):
    means = [float(data[f"{c}_{metric}_mean"]) for c in net_conds]
    cis = [float(data[f"{c}_{metric}_ci"]) for c in net_conds]
    ax3.bar(
        x_pos + offset, means, width=w, yerr=cis, capsize=4, color=color, label=mlabel
    )

ax3.set_xticks(x_pos)
ax3.set_xticklabels(net_labels)
ax3.set_ylabel(r"Plateau shear modulus [$k_B T / r_c^3$]")
ax3.set_title("Cross-Validation: Shear vs. Uniaxial vs. MEHP")
ax3.grid(True, axis="y", alpha=0.25)
ax3.legend(fontsize=8)

fig.suptitle(
    f"DPD Simple Shear & Triclinic Deformation Rheology ({n_repeats} seeds, 95% CI)",
    fontsize=13,
    fontweight="bold",
)
fig.text(0.5, 0.01, footnote, ha="center", fontsize=8, color="#555555")
plt.tight_layout(rect=(0.0, 0.04, 1.0, 0.94))
plt.show()
