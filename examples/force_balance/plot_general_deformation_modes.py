#!/usr/bin/env python
r"""
General Triclinic Deformations: Simple Shear, Pure Shear & Frame Objectivity
=============================================================================

This example demonstrates general 3D affine and triclinic box deformations in
:class:`~pylimer_tools_cpp.Box` and :class:`~pylimer_tools_cpp.MEHPSimulator`
with exact Voronoi minimum-image periodic boundary conditions:

1. **Multi-Mode Neo-Hookean Collapse & Rotational Equivalence**: Comparing Hookean
   and inverse-Langevin (:class:`~pylimer_tools_cpp.NonGaussianSpringForceEvaluator`)
   networks across uniaxial tension, equibiaxial extension, diagonal planar (pure)
   shear, and :math:`45^\circ`-rotated planar shear (requiring a full symmetric
   non-diagonal :math:`3\times 3` cell matrix).
2. **Large-Strain Simple Shear & Poynting Effect**: Measuring shear stress
   :math:`\sigma_{xy}(\gamma)`, first and second normal stress differences
   :math:`N_1 = \sigma_{xx} - \sigma_{yy}` and :math:`N_2 = \sigma_{yy} - \sigma_{zz}`,
   and the Lodge–Meissner ratio :math:`N_1 / (\gamma \sigma_{xy})` up to
   :math:`\gamma = 2.4` (well past the half-box tilt :math:`\gamma = 0.5`).
3. **Sliding vs. Fixed Entanglement Links under Simple Shear**: Comparing
   :attr:`~pylimer_tools_cpp.SlipMode.FIXED` vs.
   :attr:`~pylimer_tools_cpp.SlipMode.SLIDING`
   (:class:`~pylimer_tools_cpp.SlipLinkRelaxationSolver`) for
   :attr:`~pylimer_tools_cpp.EntanglementMode.MERGED_LINKS`.
4. **Full 6-DOF 3D Triclinic Stress Tensor & Frame Objectivity**: Validating all
   six Cauchy stress components under simultaneous unequal stretches and
   :math:`(xy, xz, yz)` shears, and verifying exact :math:`SO(3)` material frame
   objectivity :math:`\boldsymbol{\sigma}(\mathbf{Q}\mathbf{F}) = \mathbf{Q}\boldsymbol{\sigma}(\mathbf{F})\mathbf{Q}^T`.
"""

from __future__ import annotations

import copy
import math
from pathlib import Path
import pickle
import sys

import matplotlib.pyplot as plt
import numpy as np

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
from _general_deformation_runner import run_general_deformation_study  # noqa: E402
from pylimer_tools.io.bead_spring_parameter_provider import (  # noqa: E402
    ParameterType,
    get_parameters_for_polymer,
)
import pylimer_tools_cpp as pt  # noqa: E402

# %%
# Quick Live API Walkthrough: Triclinic Boxes, Simple Shear & Frame Objectivity
# -----------------------------------------------------------------------------
# We construct a small PDMS Kuhn-scale :math:`f=4` network, demonstrate
# :meth:`~pylimer_tools_cpp.Box.deformed_by` and
# :meth:`~pylimer_tools_cpp.Box.simple_shear_deformation_gradient`, verify
# :math:`SO(3)` frame objectivity to machine precision, and test ``pickle``
# round-tripping on a LAMMPS triclinic box.

params = get_parameters_for_polymer("PDMS", parameter_type=ParameterType.KUHN)
l_kuhn = float(params.get("<b>").to("nm").magnitude)
r02 = float(params.get("<b^2>").to("nm^2").magnitude)
rho_beads = float(params.get_bead_density())
gamma_conv = float(params.get_gamma_conversion_factor().to("MPa").magnitude)

n_demo_strands = 120
box_l = ((n_demo_strands * 25 + n_demo_strands // 2) / rho_beads) ** (1.0 / 3.0)
gen = pt.MCUniverseGenerator(box_l, box_l, box_l)
gen.set_seed(17)
gen.set_bead_distance(l_kuhn)
gen.set_mean_squared_bead_distance(r02)
gen.config_nr_of_mc_steps(0)
gen.add_crosslinkers(n_demo_strands // 2, 4, 2, True)
gen.add_strands(n_demo_strands, [25] * n_demo_strands, 1)
gen.link_strands_to_conversion(0.96)
demo_net = gen.get_mehp_network(entanglement_mode=pt.EntanglementMode.NONE)

sim_demo = pt.MEHPSimulator(
    demo_net, pt.HookeanForceEvaluator(3.0 / (l_kuhn**2)), False
)
sim_demo.run(pt.MEHPLinearSolverConfig())
g_demo = gamma_conv * float(np.sum(sim_demo.get_gamma_factors(r02))) / demo_net.vol

# Compose a general 3D triclinic deformation F and a rigid rotation Q
F_shear = pt.Box.simple_shear_deformation_gradient(1.25, pt.ShearPlane.XY)
F_tri = np.array(
    [[1.15, 0.35, -0.20], [0.04, 0.92, 0.22], [-0.08, 0.10, 1.0]], dtype=float
)
F_tri /= np.linalg.det(F_tri) ** (1.0 / 3.0)
theta = 0.75
Q_rot = np.array(
    [
        [math.cos(theta), -math.sin(theta), 0.0],
        [math.sin(theta), math.cos(theta), 0.0],
        [0.0, 0.0, 1.0],
    ],
    dtype=float,
)

sim_tri = copy.copy(sim_demo)
sim_tri.deform_to(demo_net.box.deformed_by(F_tri))
sim_tri.run(pt.MEHPLinearSolverConfig())
stress_tri = np.asarray(sim_tri.get_stress_tensor(), dtype=float) * gamma_conv

sim_rot = copy.copy(sim_demo)
sim_rot.deform_to(demo_net.box.deformed_by(Q_rot @ F_tri))
sim_rot.run(pt.MEHPLinearSolverConfig())
stress_rot = np.asarray(sim_rot.get_stress_tensor(), dtype=float) * gamma_conv

obj_err = float(np.linalg.norm(stress_rot - (Q_rot @ stress_tri @ Q_rot.T)))
box_lammps = pt.Box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0, 2.5, -1.5, 1.0)
assert pickle.loads(pickle.dumps(box_lammps)) == box_lammps

print(f"Equilibrium phantom modulus G = {g_demo:.4f} MPa")
print(f"F_shear(1.25, XY) determinant = {np.linalg.det(F_shear):.6f}")
print(f"SO(3) frame objectivity ||sigma(Q*F) - Q*sigma(F)*Q^T||_F = {obj_err:.3e} MPa")

# %%
# Load Multi-Seed General Deformation Study
# -----------------------------------------
cache_path = get_example_cache_path(
    "general_deformation_modes_cache.npz", "force_balance"
)
data = load_or_compute_cache(cache_path, run_general_deformation_study)
n_repeats = int(data["n_repeats"])
footnote = format_benchmark_footnote(data)
print(
    f"Ensemble ({n_repeats} seeds) max SO(3) objectivity residual: "
    f"{float(data['max_objectivity_err']):.3e} MPa"
)

# %%
# Multi-Mode Collapse, Simple Shear, Slip-Links, and 6-DOF Triclinic Stress
# -------------------------------------------------------------------------

stretches = np.asarray(data["stretches"], dtype=float)
gammas = np.asarray(data["gammas"], dtype=float)
ent_gammas = np.asarray(data["ent_gammas"], dtype=float)
g_phantom = float(data["g_phantom_mean"])

fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5))

# Panel 1: Multi-mode Mooney-Rivlin reduced stress f*(lambda)
ax1 = axes[0, 0]
mode_styles = [
    ("Uniaxial", "#1b9e77", "o"),
    ("Equibiaxial", "#d95f02", "s"),
    ("Planar (diag)", "#7570b3", "^"),
    ("Planar (45° rot)", "#e7298a", "v"),
]
fstar_hook_m = np.asarray(data["fstar_hook_mean"], dtype=float)
fstar_ng_m = np.asarray(data["fstar_ng_mean"], dtype=float)
fstar_ng_ci = np.asarray(data["fstar_ng_ci"], dtype=float)

for m_idx, (label, color, marker) in enumerate(mode_styles):
    ax1.plot(
        stretches,
        fstar_hook_m[m_idx],
        linestyle="--",
        color=color,
        alpha=0.65,
        linewidth=1.3,
        label=f"{label} (Hookean)",
    )
    ax1.errorbar(
        stretches,
        fstar_ng_m[m_idx],
        yerr=fstar_ng_ci[m_idx],
        fmt=marker + "-",
        color=color,
        linewidth=1.8,
        markersize=5,
        capsize=3,
        label=f"{label} (Padé)",
    )

ax1.axhline(
    g_phantom,
    color="black",
    linestyle=":",
    linewidth=1.2,
    label=r"$G_{\mathrm{phantom}}$",
)
ax1.set_xlabel(r"Stretch ratio $\lambda$")
ax1.set_ylabel(r"Mooney–Rivlin reduced stress $f^*$ [MPa]")
ax1.set_title("Multi-Mode Collapse & Rotational Equivalence")
ax1.grid(True, alpha=0.25)
ax1.legend(fontsize=7.5, ncol=2, loc="upper left")

# Panel 2: Simple shear Poynting effect & Lodge-Meissner ratio
ax2 = axes[0, 1]
ax2.errorbar(
    gammas,
    data["shear_xy_hook_mean"],
    yerr=data["shear_xy_hook_ci"],
    fmt="o--",
    color="#1b9e77",
    capsize=3,
    label=r"$\sigma_{xy}$ (Hookean)",
)
ax2.errorbar(
    gammas,
    data["shear_xy_ng_mean"],
    yerr=data["shear_xy_ng_ci"],
    fmt="o-",
    color="#1b9e77",
    capsize=3,
    label=r"$\sigma_{xy}$ (Padé)",
)
ax2.errorbar(
    gammas,
    data["shear_n1_hook_mean"],
    yerr=data["shear_n1_hook_ci"],
    fmt="s--",
    color="#d95f02",
    capsize=3,
    label=r"$N_1 = \sigma_{xx}-\sigma_{yy}$ (Hookean)",
)
ax2.errorbar(
    gammas,
    data["shear_n1_ng_mean"],
    yerr=data["shear_n1_ng_ci"],
    fmt="s-",
    color="#d95f02",
    capsize=3,
    label=r"$N_1$ (Padé)",
)
ax2.errorbar(
    gammas,
    data["shear_n2_ng_mean"],
    yerr=data["shear_n2_ng_ci"],
    fmt="^-",
    color="#7570b3",
    capsize=3,
    label=r"$N_2 = \sigma_{yy}-\sigma_{zz}$ (Padé)",
)
ax2.axvline(
    0.5, color="gray", linestyle=":", linewidth=1.1, label=r"$\gamma=0.5$ half-box"
)
ax2.set_xlabel(r"Simple shear strain $\gamma$")
ax2.set_ylabel("Cauchy stress [MPa]")
ax2.set_title(r"Simple Shear & Poynting Normal Stresses ($N_1, N_2$)")
ax2.grid(True, alpha=0.25)
ax2.legend(fontsize=8, loc="upper left")

# Panel 3: Entangled MERGED_LINKS FIXED vs SLIDING under simple shear
ax3 = axes[1, 0]
ax3.errorbar(
    ent_gammas,
    np.asarray(data["ent_fixed_xy_mean"]) / ent_gammas,
    yerr=np.asarray(data["ent_fixed_xy_ci"]) / ent_gammas,
    fmt="o-",
    color="#e7298a",
    capsize=3,
    label=r"$G_{\mathrm{app}} = \sigma_{xy}/\gamma$ (`SlipMode.FIXED`)",
)
ax3.errorbar(
    ent_gammas,
    np.asarray(data["ent_slide_xy_mean"]) / ent_gammas,
    yerr=np.asarray(data["ent_slide_xy_ci"]) / ent_gammas,
    fmt="s-",
    color="#66a61e",
    capsize=3,
    label=r"$G_{\mathrm{app}} = \sigma_{xy}/\gamma$ (`SlipMode.SLIDING`)",
)
ax3.axhline(
    float(data["g_ent_fixed_mean"]),
    color="#e7298a",
    linestyle="--",
    alpha=0.6,
    label=r"$G_{\mathrm{eq}}$ (FIXED)",
)
ax3.axhline(
    float(data["g_ent_slide_mean"]),
    color="#66a61e",
    linestyle="--",
    alpha=0.6,
    label=r"$G_{\mathrm{eq}}$ (SLIDING)",
)
ax3_r = ax3.twinx()
ax3_r.errorbar(
    ent_gammas,
    data["lm_ent_slide_mean"],
    yerr=data["lm_ent_slide_ci"],
    fmt="d:",
    color="#386cb0",
    capsize=3,
    label=r"$N_1 / (\gamma\sigma_{xy})$ (SLIDING)",
)
ax3_r.axhline(1.0, color="#386cb0", linestyle=":", alpha=0.5)
ax3_r.set_ylabel(r"Lodge–Meissner ratio $N_1 / (\gamma \sigma_{xy})$", color="#386cb0")
ax3_r.set_ylim(0.85, 1.15)
ax3.set_xlabel(r"Simple shear strain $\gamma$")
ax3.set_ylabel("Apparent shear modulus [MPa]")
ax3.set_title("Entangled Network Shear: Fixed vs. Sliding Slip-Links")
ax3.grid(True, alpha=0.25)
lines1, labels1 = ax3.get_legend_handles_labels()
lines2, labels2 = ax3_r.get_legend_handles_labels()
ax3.legend(lines1 + lines2, labels1 + labels2, fontsize=7.5, loc="lower left")

# Panel 4: 6-DOF general 3D triclinic Cauchy stress tensor components
ax4 = axes[1, 1]
voigt_labels = [str(lbl) for lbl in data["voigt_labels"]]
x_idx = np.arange(len(voigt_labels))
width = 0.26
ax4.bar(
    x_idx - width,
    data["tri_voigt_nh_mean"],
    width=width,
    yerr=data["tri_voigt_nh_ci"],
    capsize=3,
    color="#999999",
    label=r"Neo-Hookean $G(FF^T - I)$",
)
ax4.bar(
    x_idx,
    data["tri_voigt_hook_mean"],
    width=width,
    yerr=data["tri_voigt_hook_ci"],
    capsize=3,
    color="#1b9e77",
    label="MEHP Hookean",
)
ax4.bar(
    x_idx + width,
    data["tri_voigt_ng_mean"],
    width=width,
    yerr=data["tri_voigt_ng_ci"],
    capsize=3,
    color="#d95f02",
    label="MEHP Non-Gaussian (Padé)",
)
ax4.set_xticks(x_idx)
ax4.set_xticklabels([rf"$\sigma_{{{lbl}}}$" for lbl in voigt_labels])
ax4.set_ylabel("Excess Cauchy stress [MPa]")
ax4.set_title("General 6-DOF Triclinic Stress Tensor")
ax4.grid(True, axis="y", alpha=0.25)
ax4.legend(fontsize=8)

fig.suptitle(
    f"General Triclinic Deformations & Finite Extensibility ({n_repeats} PDMS seeds, 95% CI)",
    fontsize=13,
    fontweight="bold",
)
fig.text(0.5, 0.01, footnote, ha="center", fontsize=8, color="#555555")
plt.tight_layout(rect=(0.0, 0.03, 1.0, 0.96))
plt.show()
