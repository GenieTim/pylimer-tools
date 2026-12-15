<a id="sphx-glr-auto-examples-dpd-simulations"></a>

# Dissipative Particle Dynamics (DPD) Simulations

`pylimer-tools` provides a framework for simulating coarse-grained polymer melts
and networks using Dissipative Particle Dynamics (DPD) with slip-springs,
dynamic crosslinking, and finite-strain box deformations.
The implementation is based on Langeloth *et al.* [[LMBohmMullerPlathe13](../../acknowledgements.md#id11)],
Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](../../acknowledgements.md#id10)], and Schneider and De Pablo [[SDP23](../../acknowledgements.md#id9)].

Refer to the full documentation of the DPD simulator in the
[`DPDSimulator`](../../api/pylimer_tools_cpp.DPDSimulator.md#pylimer_tools_cpp.DPDSimulator) class for more details.

## Available Examples

- [DPD Simulations](plot_dpd_simulation.md) — Introductory
  DPD slip-spring melt walkthrough configuring step and block-averaged
  thermodynamic/stress outputs and plotting diagonal stress components,
  temperature, and pressure.
- [Multi-Scale Rheology: DPD Slip-Spring Melt vs. Crosslinked Network](plot_dpd_slipspring_rheology.md) — Multi-scale
  comparison of shear stress relaxation $G(t)$ across equilibrium
  Green–Kubo ([`Correlator`](../../api/pylimer_tools_cpp.Correlator.md#pylimer_tools_cpp.Correlator)), uniaxial step/ramp
  deformation, and static-graph Normal Mode Analysis / MEHP force balance for
  entangled melts and crosslinked $f=4$ networks.
- [In-Situ DPD Dynamic Crosslinking vs. Instantaneous MC Network Synthesis](plot_dpd_dynamic_curing_vs_mc.md) —
  Comparison of in-situ DPD dynamic crosslinking
  ([`config_bond_formation()`](../../api/pylimer_tools_cpp.DPDSimulator.md#pylimer_tools_cpp.DPDSimulator.config_bond_formation)) against
  instantaneous Monte Carlo synthesis ([`MCUniverseGenerator`](../../api/pylimer_tools_cpp.MCUniverseGenerator.md#pylimer_tools_cpp.MCUniverseGenerator))
  across curing kinetics, loop spectra, crosslink homogeneity, strand
  conformations, MEHP shear moduli, and OpenMP RNG determinism.
- [DPD Simple Shear & Triclinic Deformation Rheology](plot_dpd_shear_deformation.md) — Simple
  shear ($\gamma = 1.0 > 0.5$) and combined $(xy, xz)$ triclinic
  box deformations using exact Voronoi minimum-image PBC and LLL-reduced
  neighbour lists, with Poynting normal stress $N_1(t)$ and cross-validation
  against uniaxial DPD and MEHP.

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->
