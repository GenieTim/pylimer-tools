# Examples

The following gallery contains example scripts demonstrating the usage of various features in pylimer-tools.
Each script is designed to illustrate a specific functionality or analysis method available in the library.

Please be aware that the system sizes and simulation trajectory times are not representative of real-world applications.
These examples are primarily for educational purposes and to showcase the capabilities and usage of pylimer-tools.

## Running the Examples

To run the examples, you can execute the scripts directly in your Python environment.
Make sure you have pylimer-tools installed and the necessary dependencies are met.
Some examples require specific input files, such as LAMMPS data or output files.
All these files are part of the pylimer-tools test suite.
You can either download them from the [GitHub repository](https://github.com/GenieTim/pylimer-tools),
where you find them in the folder tests/pylimer_tools/fixtures,
in which case you will have to adjust the file paths in the examples accordingly,
or you can clone the entire repository and switch to the directory of the example script you want to run.
Then, run the script directly from there.

## Cached Study Data

Longer ensemble studies load precomputed `.npz` results from each suite’s `data/` directory via `examples/_example_cache.py` so documentation builds and interactive inspection stay fast.
To recompute cached study data locally:

- Pass `--recompute` on the command line (or set `PYLIMER_RECOMPUTE_CACHE=1`) when running a cached `plot_*.py` script.
- Run a suite’s `data/_recompute_caches.py` script to regenerate one or more caches in that suite (many accept `--*-only` flags).
- Control parallel worker count with `--workers N` / `-j N` or `PYLIMER_NUM_WORKERS=N`.

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->

## Dissipative Particle Dynamics (DPD) Simulations

`pylimer-tools` provides a framework for simulating coarse-grained polymer melts
and networks using Dissipative Particle Dynamics (DPD) with slip-springs,
dynamic crosslinking, and finite-strain box deformations.
The implementation is based on Groot and Warren [[GW97](../acknowledgements.html.md#id26)],
Langeloth *et al.* [[LMBohmMullerPlathe13](../acknowledgements.html.md#id11)], Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](../acknowledgements.html.md#id10)], and
Schneider and De Pablo [[SDP23](../acknowledgements.html.md#id9)]. [Reproducing Published DPD Procedures](../dpd_reference_procedures.html.md#dpd-reference-procedures) lists how to
configure the simulator for the procedures of these and other reference papers
(Nikunen *et al.* [[NVK07](../acknowledgements.html.md#id27)], Masubuchi *et al.* [[MLBohm+16](../acknowledgements.html.md#id28)]).

Refer to the full documentation of the DPD simulator in the
[`DPDSimulator`](../api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator) class for more details.

### Available Examples

- [DPD Fundamentals: Reproducing Groot & Warren (1997)](dpd_simulations/plot_dpd_groot_warren_validation.html.md) —
  Temperature control against the time step, the equation of state, and a
  demixing A/B fluid with per-type repulsions
  ([`config_pair_a()`](../api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_pair_a)), as in
  Groot and Warren [[GW97](../acknowledgements.html.md#id26)].
- [Uncrossable DPD Chains: Reproducing Nikunen et al. (2007)](dpd_simulations/plot_dpd_nikunen_bond_rest_length.html.md) —
  Stiff bonds with a rest length
  ([`config_bond_rest_length()`](../api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_bond_rest_length)) that make
  chains uncrossable for strong repulsions, reproducing the bond-length statistics of
  Nikunen *et al.* [[NVK07](../acknowledgements.html.md#id27)].
- [DPD Simulations](dpd_simulations/plot_dpd_simulation.html.md) — Introductory
  DPD slip-spring melt walkthrough configuring step and block-averaged
  thermodynamic/stress outputs and plotting diagonal stress components,
  temperature, and pressure.
- [Multi-Scale Rheology: DPD Slip-Spring Melt vs. Crosslinked Network](dpd_simulations/plot_dpd_slipspring_rheology.html.md) — Multi-scale
  comparison of shear stress relaxation $G(t)$ across equilibrium
  Green–Kubo ([`Correlator`](../api/pylimer_tools_cpp.Correlator.html.md#pylimer_tools_cpp.Correlator)), uniaxial step/ramp
  deformation, and static-graph Normal Mode Analysis / MEHP force balance for
  entangled melts and crosslinked $f=4$ networks.
- [In-Situ DPD Dynamic Crosslinking vs. Instantaneous MC Network Synthesis](dpd_simulations/plot_dpd_dynamic_curing_vs_mc.html.md) —
  Comparison of in-situ DPD dynamic crosslinking
  ([`config_bond_formation()`](../api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_bond_formation)) against
  instantaneous Monte Carlo synthesis ([`MCUniverseGenerator`](../api/pylimer_tools_cpp.MCUniverseGenerator.html.md#pylimer_tools_cpp.MCUniverseGenerator))
  across curing kinetics, loop spectra, crosslink homogeneity, strand
  conformations, MEHP shear moduli, and OpenMP RNG determinism.
- [DPD Simple Shear & Triclinic Deformation Rheology](dpd_simulations/plot_dpd_shear_deformation.html.md) — Simple
  shear ($\gamma = 1.0 > 0.5$) and combined $(xy, xz)$ triclinic
  box deformations using exact Voronoi minimum-image PBC and LLL-reduced
  neighbour lists, with Poynting normal stress $N_1(t)$ and cross-validation
  against uniaxial DPD and MEHP.

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->

## Force Balance, Maximum Entropy Homogenization Procedures

pylimer-tools provides a unified implementation of the Force Balance [[BG25](../acknowledgements.html.md#id12)], Maximum Entropy Homogenization Procedure (MEHP) [[Gus19](../acknowledgements.html.md#id8)] to reduce polymer networks to their minimum energy, maximum entropy homogenized state.
This is useful for predicting the (phantom) equilibrium shear modulus of the network.

The unified architecture coordinates a canonical [`MEHPNetwork`](../api/pylimer_tools_cpp.MEHPNetwork.html.md#pylimer_tools_cpp.MEHPNetwork) (supporting phantom networks, fixed merged entanglement links via [`MERGED_LINKS`](../api/pylimer_tools_cpp.EntanglementMode.html.md#pylimer_tools_cpp.EntanglementMode.MERGED_LINKS), and compliant coupling springs via [`SPRING`](../api/pylimer_tools_cpp.EntanglementMode.html.md#pylimer_tools_cpp.EntanglementMode.SPRING)), a stateless [`MEHPForceEvaluator`](../api/pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator) ([`HookeanForceEvaluator`](../api/pylimer_tools_cpp.HookeanForceEvaluator.html.md#pylimer_tools_cpp.HookeanForceEvaluator), [`NonGaussianSpringForceEvaluator`](../api/pylimer_tools_cpp.NonGaussianSpringForceEvaluator.html.md#pylimer_tools_cpp.NonGaussianSpringForceEvaluator), or custom Python subclasses), and interchangeable [`MEHPSolver`](../api/pylimer_tools_cpp.MEHPSolver.html.md#pylimer_tools_cpp.MEHPSolver) strategies inside [`MEHPSimulator`](../api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator):

- [`LinearSystemMEHPSolver`](../api/pylimer_tools_cpp.LinearSystemMEHPSolver.html.md#pylimer_tools_cpp.LinearSystemMEHPSolver) ([`MEHPLinearSolverConfig`](../api/pylimer_tools_cpp.MEHPLinearSolverConfig.html.md#pylimer_tools_cpp.MEHPLinearSolverConfig)): The fastest solver for linear Hookean networks with fixed entanglement links ([`FIXED`](../api/pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode.FIXED)) or springs, assembling and solving a sparse graph-Laplacian linear system (including [`AMG_PCG`](../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.AMG_PCG) aggregation-based Algebraic Multigrid PCG, and optional GPU Metal acceleration via [`METAL_CG`](../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.METAL_CG)).
- [`SlipLinkRelaxationSolver`](../api/pylimer_tools_cpp.SlipLinkRelaxationSolver.html.md#pylimer_tools_cpp.SlipLinkRelaxationSolver) ([`MEHPSlipLinkSolverConfig`](../api/pylimer_tools_cpp.MEHPSlipLinkSolverConfig.html.md#pylimer_tools_cpp.MEHPSlipLinkSolverConfig)): An iterative alternating coordinate and contour-partition relaxation solver for Hookean networks that supports dynamic contour slipping ([`SLIDING`](../api/pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode.SLIDING)) and slip-link swapping as well as fixed links ([`FIXED`](../api/pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode.FIXED)). Supports [`SlipLinkRelaxationMethod`](../api/pylimer_tools_cpp.SlipLinkRelaxationMethod.html.md#pylimer_tools_cpp.SlipLinkRelaxationMethod) choices: [`GAUSS_SEIDEL`](../api/pylimer_tools_cpp.SlipLinkRelaxationMethod.html.md#pylimer_tools_cpp.SlipLinkRelaxationMethod.GAUSS_SEIDEL) (default), [`ANDERSON_ACCELERATED`](../api/pylimer_tools_cpp.SlipLinkRelaxationMethod.html.md#pylimer_tools_cpp.SlipLinkRelaxationMethod.ANDERSON_ACCELERATED) (DIIS fixed-point acceleration), and [`ALTERNATING_AMG`](../api/pylimer_tools_cpp.SlipLinkRelaxationMethod.html.md#pylimer_tools_cpp.SlipLinkRelaxationMethod.ALTERNATING_AMG) (alternating global SA-AMG coordinate solves and closed-form partition updates).
- [`NonlinearOptimizationSolver`](../api/pylimer_tools_cpp.NonlinearOptimizationSolver.html.md#pylimer_tools_cpp.NonlinearOptimizationSolver) ([`MEHPNonlinearSolverConfig`](../api/pylimer_tools_cpp.MEHPNonlinearSolverConfig.html.md#pylimer_tools_cpp.MEHPNonlinearSolverConfig)): A general energy minimization solver supporting linear and non-linear constitutive force potentials (e.g., [`NonGaussianSpringForceEvaluator`](../api/pylimer_tools_cpp.NonGaussianSpringForceEvaluator.html.md#pylimer_tools_cpp.NonGaussianSpringForceEvaluator) or custom Python [`MEHPForceEvaluator`](../api/pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator) subclasses) on phantom and fixed-entanglement networks via [`NonlinearSolverAlgorithm`](../api/pylimer_tools_cpp.NonlinearSolverAlgorithm.html.md#pylimer_tools_cpp.NonlinearSolverAlgorithm): `.NEWTON_CG` (default, matrix-free $3\times 3$ block-Jacobi preconditioned Newton-CG) or one of the NLopt algorithms.

#### NOTE
**When to use** [`METAL_CG`](../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.METAL_CG) **(Apple Silicon GPU):**
`SLESolver.METAL_CG` is beneficial for large 3D polymer networks
($N_{\text{links}} \gtrsim 15{,}000\text{--}30{,}000$) at moderate
tolerances (`residual_reduction >= 1e-6`), delivering ~1.4x–3.3x speedup
over CPU [`CONJUGATE_GRADIENT`](../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.CONJUGATE_GRADIENT) via
`float32` 3D-block Jacobi-preconditioned Conjugate Gradient. For smaller
networks or tighter tolerances (`< 1e-6`), CPU
[`CONJUGATE_GRADIENT`](../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.CONJUGATE_GRADIENT) (or
[`ACCELERATE_LDLT`](../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.ACCELERATE_LDLT) on small/medium
networks) is recommended; `METAL_CG` automatically polishes in CPU
`float64` if the `float32` residual floor is insufficient.

### Sampling Entanglements

Entanglements can be sampled in two ways:

1. **On-demand bounding-box sampling** (default): Computes per-strand bounding boxes and regenerates candidate strand beads on demand, matching discrete bead-level fidelity with ~74% lower peak total RSS (~87% lower net memory above the Python baseline at ~757k beads).
2. **Discrete full-universe sampling**: Directly on explicit bead coordinates in a [`Universe`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe).

Both methods support [`EntanglementFilteringMode`](../api/pylimer_tools_cpp.EntanglementFilteringMode.html.md#pylimer_tools_cpp.EntanglementFilteringMode) for topological leaf peeling of dangling and soluble fractions.

See:

- [Force Balance](force_balance/plot_force_balance.html.md) for an introductory walkthrough of loading a network, sampling static entanglement links, relaxing forces with [`LinearSystemMEHPSolver`](../api/pylimer_tools_cpp.LinearSystemMEHPSolver.html.md#pylimer_tools_cpp.LinearSystemMEHPSolver), and decomposing directional moduli against the phantom baseline,
- [MEHP Force Relaxation](force_balance/plot_force_relaxation.html.md) for using interchangeable [`MEHPForceEvaluator`](../api/pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator) models (Hookean, inverse-Langevin, and custom Python evaluators) and solver strategies inside [`MEHPSimulator`](../api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator),
- [Deformation Experiment](force_balance/plot_fb_deformation_exp.html.md) for measuring the shear modulus via uniaxial deformation and Cauchy deviatoric stress as an alternative to equilibrium $\Gamma$ factors,
- [Entanglement Sampling Methods](force_balance/plot_entanglement_sampling_comparison.html.md) for a detailed benchmark and comparison of discrete vs. on-demand sampling methods,
- [Entanglement Links vs. Springs](force_balance/plot_entanglement_link_vs_spring.html.md) for the difference between modeling entanglements as rigid merged links ([`MERGED_LINKS`](../api/pylimer_tools_cpp.EntanglementMode.html.md#pylimer_tools_cpp.EntanglementMode.MERGED_LINKS)) versus compliant Hookean springs ([`SPRING`](../api/pylimer_tools_cpp.EntanglementMode.html.md#pylimer_tools_cpp.EntanglementMode.SPRING)),
- [Slipping vs. Fixed Entanglement Links](force_balance/plot_slipping_vs_fixed_links.html.md) for a comparison of dynamic contour slipping ([`SLIDING`](../api/pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode.SLIDING)) versus fixed entanglement links ([`FIXED`](../api/pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode.FIXED)) using [`SlipLinkRelaxationSolver`](../api/pylimer_tools_cpp.SlipLinkRelaxationSolver.html.md#pylimer_tools_cpp.SlipLinkRelaxationSolver),
- [Inactive Removal & Sampling](force_balance/plot_inactive_removal_and_sampling.html.md) for the removal of inactive strands/entanglements via [`StructureSimplificationMode`](../api/pylimer_tools_cpp.StructureSimplificationMode.html.md#pylimer_tools_cpp.StructureSimplificationMode) and the impact of pre-filtering dangling chains during entanglement sampling,
- [Polydispersity Study](force_balance/plot_polydispersity_study.html.md) for the effect of precursor strand length polydispersity on equilibrium shear modulus and defect fractions,
- [Sampling Cut-Off Effect](force_balance/plot_sampling_cutoff_effect.html.md) for the effect of the entanglement link sampling cut-off distance on the equilibrium shear modulus, investigating pre-strain distortions, link vs. spring representations, and interactions with strand length $N$, conversion $p$, and stoichiometric imbalance $r$,
- [Representative Volume Study for PDMS Networks](force_balance/plot_representative_volume_pdms.html.md) for a representative volume element (RVE) study of realistic PDMS networks across chain length $N$, conversion $p$, stoichiometric imbalance $r$, and ensemble sample count,
- [Mean-Field Theory (MMT) vs. Spatial MC + MEHP Across Gelation & Loop Regimes](force_balance/plot_mmt_vs_mehp_gelation_and_loops.html.md) for comparing Miller–Macosko theory (MMT) with 3D spatial MC + MEHP across the gelation threshold, stoichiometric imbalance, and dilution-induced intramolecular loop regimes,
- [Finite Extensibility & Large-Strain Stiffening](force_balance/plot_finite_extensibility_deformation.html.md) for large-strain stiffening and lock-up regularization using [`NonGaussianSpringForceEvaluator`](../api/pylimer_tools_cpp.NonGaussianSpringForceEvaluator.html.md#pylimer_tools_cpp.NonGaussianSpringForceEvaluator) and custom regularized evaluators on unimodal vs. bimodal PDMS networks,
- [Multi-Chemistry Crossover & Coarse-Graining Invariance (GAUSSIAN vs. KUHN vs. KG_LJ)](force_balance/plot_multichemistry_and_coarse_graining.html.md) for universal $M_c / M_e$ crossover scaling across five polymer chemistries and coarse-graining invariance across `GAUSSIAN`, `KUHN`, and `KG_LJ` parameterizations, and
- [General Triclinic Deformations: Simple Shear, Pure Shear & Frame Objectivity](force_balance/plot_general_deformation_modes.html.md) for general 3D triclinic and affine deformations, large-strain simple shear and Poynting normal stresses, sliding vs. fixed entanglement links, and $SO(3)$ material frame objectivity.

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->

## Network Generation

pylimer-tools includes a powerful Monte Carlo-based network generator for creating realistic polymer systems.
This tool is particularly useful for generating quick initial configurations for molecular dynamics simulations,
or for doing fast predictions of the viscoelasticity using the [`NormalModeAnalyzer`](../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer) or the
[`MEHPSimulator`](../api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) and its solver strategies.

For more options, examples and advanced usage, see the [test suite](https://github.com/GenieTim/pylimer-tools/tree/main/tests)
and the [src](../modules.html.md) API reference, particularly of the [`MCUniverseGenerator`](../api/pylimer_tools_cpp.MCUniverseGenerator.html.md#pylimer_tools_cpp.MCUniverseGenerator) class.

The network generation system allows you to:

- Create end-linked, tetra-PEG, polydisperse, and vulcanized polymer networks with controllable topology
- Generate solvent chains, monofunctional dangling ends, and multi-component mixtures
- Control crosslinking conversion, loop formation weights, and spatial cutoff providers
- Set realistic bead distances, masses, and box sizes for LAMMPS export

The [`MCUniverseGenerator`](../api/pylimer_tools_cpp.MCUniverseGenerator.html.md#pylimer_tools_cpp.MCUniverseGenerator) class is the main interface for network generation.
The initial method was introduced in Gusev [[Gus19](../acknowledgements.html.md#id8)];
the current implementation is more powerful, as needed for Bernhard and Gusev [[BG25](../acknowledgements.html.md#id12)].

- **Simple Crosslinked Network** (`plot_simple_crosslinked_network.py`): Minimal end-linked polymer network generation, mass assignment, LAMMPS data export, and crosslinker functionality analysis.
- **Adding Topology Information** (`plot_add_angles.py`): Automatic detection and addition of bond angles and dihedral angles prior to LAMMPS export.
- **Multi-Component System** (`plot_multi_component_system.py`): Combining bifunctional strands, crosslinkers, solvent chains, and monofunctional chains in a single network.
- **Polydisperse Network** (`plot_polydisperse_system.py`): Sampling log-normal strand lengths and verifying the realized polydispersity index.
- **Tetra-PEG Network Generation** (`plot_tetra_peg_network.py`): Building star-polymer precursors and linking strand ends to form a tetra-PEG hydrogel/elastomer model.
- **Generate Vulcanized Networks** (`plot_vulcanized_network.py`): Sampling random crosslinks on a polymer melt and contracting crosslink bonds to form vulcanized junctions.
- **Custom Crosslinking Callbacks** (`plot_custom_crosslinking_callback.py`): Using `link_strands_callback` to stop crosslinking dynamically based on conversion or soluble fraction.
- **Monte Carlo Configuration** (`plot_monte_carlo_configuration.py`): Comparing spatial z-score cutoffs and primary/secondary loop probability weights on runtime and loop fractions.
- **Sampling Beads** (`plot_chain_equilibration_modes.py`): Bond length distribution and runtime of Metropolis steps compared with exact sampling of Gaussian chains.
- **Algorithmic & PBC Failure Modes** (`plot_mc_cutoff_and_pbc_artifacts.py`): Multi-seed ensemble study quantifying `MaxDistanceProvider` tail truncation and `assume_box_large_enough` minimum-image collapse.

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->

## Normal Mode Analysis

`pylimer-tools` provides a normal mode analysis (NMA) implementation to predict the loss and storage modulus of polymer networks
as published in Gusev and Bernhard [[GB24](../acknowledgements.html.md#id7)].
This is useful for understanding the viscoelastic properties of the network.
The corresponding class is [`NormalModeAnalyzer`](../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer).

### Available Examples

- [Normal Mode Analysis (NMA)](normal_mode_analysis/plot_normal_mode_analysis.html.md) — Introductory
  comparison of exact eigenvalue decomposition against approximate spectral solvers
  ([`KPMConfig`](../api/pylimer_tools_cpp.KPMConfig.html.md#pylimer_tools_cpp.KPMConfig), [`SLQConfig`](../api/pylimer_tools_cpp.SLQConfig.html.md#pylimer_tools_cpp.SLQConfig),
  and [`HybridConfig`](../api/pylimer_tools_cpp.HybridConfig.html.md#pylimer_tools_cpp.HybridConfig)) on a sample polymer network.
- [KPM, SLQ & Hybrid vs. Full Eigenvalue Normal Mode Analysis for PDMS Networks](normal_mode_analysis/plot_kpm_vs_exact_pdms.html.md) — Large-scale
  comparison of KPM, SLQ, and Hybrid approximations against full eigenvalue
  decomposition across chain length, cross-link conversion, stoichiometry, and
  RVE box size for realistic PDMS networks with on-demand entanglement sampling.
- [When KPM Fails in Normal Mode Analysis: Percolation, Dangling Modes & HybridConfig](normal_mode_analysis/plot_kpm_limitations_and_hybrid.html.md) — Analysis
  of KPM low-frequency failure modes near percolation and in dangling-brush
  topologies (Jackson-kernel smearing and eigenvector localization), recovery via
  [`HybridConfig`](../api/pylimer_tools_cpp.HybridConfig.html.md#pylimer_tools_cpp.HybridConfig), and the physics boundary between NMA
  and [`MEHPSimulator`](../api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator).
- [Topological Drivers of Viscoelasticity and Normal Mode Eigenvalue Correlations](normal_mode_analysis/plot_topology_eigenvalues_viscoelasticity.html.md) —
  Quantitative factor decomposition of $G_{\text{eq}}$, $G'(\omega)$,
  and $G''(\omega)$ (entanglements, loops, dangling/free chains, and
  strand-length distribution), ensemble correlations between normal mode eigenvalues
  and topological descriptors, and mode-resolved eigenvector participation across
  the spectrum.

### Metal GPU Acceleration for KPM and SLQ

On Apple Silicon, both KPM ([`chebyshev_moments()`](../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer.chebyshev_moments),
[`density_of_states()`](../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer.density_of_states), and
[`solve_approx()`](../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer.solve_approx) with [`KPMConfig`](../api/pylimer_tools_cpp.KPMConfig.html.md#pylimer_tools_cpp.KPMConfig))
and SLQ ([`solve_approx()`](../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer.solve_approx) with
[`SLQConfig`](../api/pylimer_tools_cpp.SLQConfig.html.md#pylimer_tools_cpp.SLQConfig)) support Metal GPU acceleration.

* **Performance:** KPM uses the Chebyshev product identity
  ($T_{2k}(x) = 2 T_k(x)^2 - 1$, $T_{2k+1}(x) = 2 T_k(x) T_{k+1}(x) - T_1(x)$)
  to evaluate $M$ moments in $\lfloor M/2 \rfloor$ SpMM steps, followed by an
  $O(Q \log Q)$ DCT-III quadrature reconstruction. Metal SLQ runs batched Lanczos
  iterations on the GPU with `float64` tridiagonal eigensolve on the CPU.
* **Precision:** Metal compute kernels execute in `float32` precision (using two-level
  `simd_sum` reductions with `float64` CPU accumulation for KPM moments and tridiagonal
  eigensolves), resulting in differences well below stochastic trace estimation variance.
* **Automatic backend selection:** `ComputeBackend.AUTO` (the default in
  [`KPMConfig`](../api/pylimer_tools_cpp.KPMConfig.html.md#pylimer_tools_cpp.KPMConfig) and [`SLQConfig`](../api/pylimer_tools_cpp.SLQConfig.html.md#pylimer_tools_cpp.SLQConfig))
  automatically uses CPU for smaller networks ($N < 3000$) to avoid GPU launch
  overhead and dispatches to Metal for larger networks ($N \ge 3000$). Pass
  `backend=ComputeBackend.METAL` to force Metal for any network size.

### AMG-Preconditioned LOBPCG and Accelerate Sparse Solvers

* **\`\`NormalModeSolver.AMG_LOBPCG\`\`:** Computes the lowest normal modes of large sparse
  Laplacians using Smoothed-Aggregation AMG preconditioned block LOBPCG in `float64`,
  handling disconnected components and analytical constant zero modes directly. With
  `NormalModeSolver.AUTO`, sparse eigenvalue requests dispatch automatically to
  `AMG_LOBPCG` when `N > 5000`, `num_modes <= 256`, and
  `num_modes < N / 4` (`nrOfEigenvalues` in C++; applies regardless of whether
  eigenvectors are requested).
* **Apple Accelerate:** On macOS, sparse shift-invert solves in Spectra leverage
  Apple’s Accelerate framework (`AccelerateLLT` / `AccelerateLDLT`); the
  DCT-III transforms in KPM use Eigen’s FFT.

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->

## File I/O: Readers & Writers

`pylimer-tools` provides comprehensive support for reading and writing LAMMPS and simulator file formats, enabling seamless integration with molecular dynamics workflows.

The library supports four main file I/O workflows:

1. **Reading LAMMPS data & trajectory files** — Complete system configurations and streaming dump snapshots
2. **Writing & converting LAMMPS data files** — Custom atom styles, extracted frames, and bond-swapping molecule indices
3. **Reading LAMMPS & simulator output files** — Thermodynamic logs, time/correlation/histogram averages, and DPD outputs
4. **Caching & unit conversions** — Automatic reader caching and LAMMPS-to-SI unit conversions

**Structure & Trajectory Readers**

- **Data File Reader** (`plot_data_file_reader.py`): Load single or sequential LAMMPS data files via [`UniverseSequence`](../api/pylimer_tools_cpp.UniverseSequence.html.md#pylimer_tools_cpp.UniverseSequence) and inspect atom/bond counts.
- **Dump File Reader** (`plot_dump_file_reader.py`): Read LAMMPS trajectory dump files with [`UniverseSequence`](../api/pylimer_tools_cpp.UniverseSequence.html.md#pylimer_tools_cpp.UniverseSequence) and [`DumpFileReader`](../api/pylimer_tools_cpp.DumpFileReader.html.md#pylimer_tools_cpp.DumpFileReader).
- **Streaming Dump File Reader** (`plot_memory_efficient_dump_file_reading.py`): Process large trajectories frame-by-frame with `forget_at_index` to maintain a flat RSS memory footprint.

**Data File Writers & Converters**

- **Data File Writer** (`plot_data_file_writer.py`): Export universes with [`DataFileWriter`](../api/pylimer_tools_cpp.DataFileWriter.html.md#pylimer_tools_cpp.DataFileWriter), including custom `AtomStyle.FULL` formats and bond-swap molecule indexing.
- **Extract Trajectory Frame** (`plot_convert_trajectory_to_frame.py`): Extract a snapshot from a LAMMPS dump trajectory and save it as a standalone data file.
- **Convert for Bond Swapping** (`plot_convert_for_bond_swapping.py`): Re-index molecule IDs by distance from crosslinkers for constant-strand-length LAMMPS `fix bond/swap`.

**Log, Averaged & Simulator Output Readers**

- **Log & Thermo File Reader** (`plot_log_thermo_file_reader.py`): Parse multi-section LAMMPS `thermo` logs with `read_log_file`.
- **Time-Averaged Data Reader** (`plot_time_averaged_data_reader.py`): Read scalar and sectioned vector outputs from `fix ave/time` via `read_averages_file`.
- **Correlated Averages Reader** (`plot_correlated_averages_reader.py`): Load autocorrelation outputs from `fix ave/correlate` and `fix ave/correlate/long`.
- **Histogram Reader** (`plot_histogram_reader.py`): Parse and plot histogram outputs from `fix ave/hist`.
- **pylimer-tools Output Reader** (`plot_pylimer_tools_output_reader.py`): Read averaged simulation outputs produced by `pylimer-tools` simulators via `read_avg_file`.

**Caching & Units**

- **Performance and Caching** (`plot_performance_caching.py`): Compare uncached vs. cached thermo parsing with `extract_thermo_params`.
- **Unit Conversion** (`plot_unit_conversion.py`): Convert between LAMMPS unit styles (`real`, `metal`, `si`, `nano`, `lj`) and SI units via `UnitStyleFactory`.

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->

## Rouse & Brownian Dynamics Simulations

pylimer-tools provides an implicit time-stepping Rouse and Brownian dynamics
simulator for polymer chains and general Hookean spring networks via
[`RouseBrownianSimulator`](../api/pylimer_tools_cpp.RouseBrownianSimulator.html.md#pylimer_tools_cpp.RouseBrownianSimulator), returning dynamical observables
in [`RouseSimulationResult`](../api/pylimer_tools_cpp.RouseSimulationResult.html.md#pylimer_tools_cpp.RouseSimulationResult).

At each time step $\Delta t$, the positions $\mathbf{r}_t \in \mathbb{R}^{N \times 3}$
are advanced using the unconditionally stable backward-Euler discretization of the
overdamped Langevin equation on the scalar graph Laplacian $\mathbf{L}$:

$$
\left(\mathbf{I} + \Delta t \frac{k}{\gamma} \mathbf{L}\right) \mathbf{r}_{t+\Delta t}
= \mathbf{r}_t + \frac{\Delta t}{\gamma} \mathbf{F}_{\text{ext}} + \sqrt{2 D \Delta t}\,\boldsymbol{\xi}_t,
$$

where $k$ is the spring constant, $\gamma$ is the bead friction coefficient,
$D = k_B T / \gamma$ is the bare bead diffusion coefficient, and
$\boldsymbol{\xi}_t$ has i.i.d. standard normal entries. All three Cartesian
coordinates share a single sparse factorization of
$\mathbf{A} = \mathbf{I} + \Delta t \frac{k}{\gamma} \mathbf{L}$, configurable
through [`RouseSolverType`](../api/pylimer_tools_cpp.RouseSolverType.html.md#pylimer_tools_cpp.RouseSolverType) (direct sparse LDLT, direct sparse
LLT, or iterative Conjugate Gradient; by default, it is chosen automatically).

See:

- [Rouse & Brownian Dynamics Simulation](rouse_simulations/plot_rouse_brownian_simulation.html.md) for
  deterministic normal-mode relaxation, linear solver comparison, external-force
  drift and creep/recoil, and stochastic Rouse MSD and end-to-end relaxation dynamics
  (including multi-tau analysis with [`Correlator`](../api/pylimer_tools_cpp.Correlator.html.md#pylimer_tools_cpp.Correlator)).
- [Polymer Architectures & Resistance-Fluctuation Duality in Rouse Dynamics](rouse_simulations/plot_rouse_topologies_and_resistance.html.md) for
  dynamics across linear, ring, star, complete, and weighted topologies and the exact
  fluctuation-resistance duality connecting [`RouseBrownianSimulator`](../api/pylimer_tools_cpp.RouseBrownianSimulator.html.md#pylimer_tools_cpp.RouseBrownianSimulator)
  and [`ResistanceDistanceAnalysis`](../api/pylimer_tools_cpp.ResistanceDistanceAnalysis.html.md#pylimer_tools_cpp.ResistanceDistanceAnalysis).

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->

## Structure Analysis

pylimer-tools offers various tools to manipulate and analyze the topology of polymer networks.

Here you can find examples of some of the functionality provided by the package.

### Decomposing Crosslinked Networks to Chains

There are a number of ways how a given [`Universe`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) can be decomposed.

The most common use case is to decompose a crosslinked network into its constituent chains, which can then be used for further analysis or processing.

To find the chains, there are two main approaches:

- Removing the crosslinkers and analysing the remaining polymer strands using [`get_molecules()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.get_molecules)
- Decomposing the network to chains, but keeping the crosslinkers in place, possibly being repeated in all the chains it is associated with. This decomposition can be done using the [`get_chains_with_crosslinker()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.get_chains_with_crosslinker) method.

pylimer-tools also provides a more advanced method for decomposing networks:

- If you removed the junctions yourself, you can use [`get_clusters()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.get_clusters)

If you want even more control, you could assemble your own decomposition algorithm using the [`Universe`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) class and its methods, such as [`get_atoms_connected_to()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.get_atoms_connected_to).

See [Decompose/Split Structure](structure_analysis/plot_decompose_structure.html.md) for network decomposition examples,
[End-to-End Distribution](structure_analysis/plot_end_to_end_distribution.html.md) for computing chain end-to-end distance distributions, and
[Extract Synthesis Parameters](structure_analysis/plot_structure_analysis.html.md) for extracting synthesis parameters ($r$, $p$, $f$) via [`compute_stoichiometric_imbalance()`](../pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_stoichiometric_imbalance), [`compute_crosslinker_conversion()`](../pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_crosslinker_conversion), and [`determine_functionality_per_type()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.determine_functionality_per_type).

### Miller–Macosko Theory

The structure of ideal, loop-free networks can be predicted from $r$, $p$, and $f$ with
[`miller_macosko_theory`](../pylimer_tools.calc.html.md#module-pylimer_tools.calc.miller_macosko_theory) and [`miller_macosko_generalizations`](../pylimer_tools.calc.html.md#module-pylimer_tools.calc.miller_macosko_generalizations).

See [Reproducing Published Miller–Macosko Computations](structure_analysis/plot_miller_macosko_literature.html.md) for how to reproduce published computations.

### Finding Loops

You can also find loops in the network using the [`find_loops()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.find_loops) method.

If you want to count the number of loops present in the network, as a function of their length, you can use the [`count_loop_lengths()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.count_loop_lengths) method.

Finally, to find the shortest loop a specific atom is involved in, you can use the [`find_minimal_order_loop_from()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.find_minimal_order_loop_from) method.

See [Loop Finding and Analysis](structure_analysis/plot_loop_analysis.html.md) for an interactive demonstration.

#### CAUTION
There are exponentially many paths between two crosslinkers of a network,
and you may run out of memory when using these functions, if your network is lattice-like.

### Topological Leaf Pruning & Active Core

To identify the topologically active 2-core of a network (pruning dangling branches,
1-core trees, and unconnected/free chains), you can use
[`peel_topological_leaves()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.peel_topological_leaves) or
[`identify_active_atoms()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.identify_active_atoms).

#### NOTE
Topological leaf pruning operates purely on crosslinker connectivity
(`strand_from` / `strand_to`) and ignores atom coordinates and periodic
boundary conditions (PBC). As a result, it cannot distinguish a local
(non-PBC, zero-tension) loop from a PBC-spanning (elastically active) loop.
(Note that in an entangled network, even a non-PBC primary loop can become
elastically active if an entanglement or slip-link is associated with it.)
See [Topological Leaf Pruning vs. PBC-Aware Force Balance](structure_analysis/plot_topological_leaf_pruning_vs_pbc.html.md)
for a side-by-side comparison with PBC- and/or entanglement-aware force-balance relaxation
([`MEHPSimulator`](../api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator)).

### Topological Resistance Distance & Commute Times

For cyclic and cross-linked networks where many parallel pathways connect pairs of nodes,
[`ResistanceDistanceAnalysis`](../api/pylimer_tools_cpp.ResistanceDistanceAnalysis.html.md#pylimer_tools_cpp.ResistanceDistanceAnalysis) computes effective resistances
$R_{ij}$, the Kirchhoff index $K(G)$, the Moore-Penrose pseudo-inverse
$\mathbf{L}^+$, random-walk commute times $C_{ij}$, and node resistance
centralities directly from a [`Universe`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), sparse graph
Laplacian matrix, or weighted edge list.

See [Topological Resistance Distance & Commute Time Analysis](structure_analysis/plot_resistance_distance_analysis.html.md) for
analytical verifications, matrix diagnostics, and performance benchmarks on crosslinked networks, and
[Topological Effective Resistance vs. Spatial Stress Concentration in Defect-Rich Networks](structure_analysis/plot_resistance_vs_mehp_stress.html.md) for a multi-seed comparison
of Foster’s edge leverage ($w_s R_{AB}$) and node resistance centrality against
[`MEHPSimulator`](../api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) force-balance load bearing in defect-rich networks.

### Topological Loop-Catenation Entanglement Detection

Mutually catenated polymer loops with non-zero signed Gauss linking number
($|\mathrm{Lk}| \ge 1$) form topologically permanent entanglements that
cannot unravel. [`find_loop_entanglements()`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.find_loop_entanglements)
evaluates exact periodic signed crossings for explicit loop pairs, while
[`detect_loop_entanglements()`](../api/pylimer_tools_cpp.detect_loop_entanglements.html.md#pylimer_tools_cpp.detect_loop_entanglements) extracts short contractible
cycles across a [`Universe`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) (via 2-core leaf peeling
and a $\mathrm{GF}(2)$ minimum cycle basis), filters out reverse-wrapping
zero-linking pokes, deduplicates multi-cycle crossings per strand pair, and
returns [`LoopEntanglementResult`](../api/pylimer_tools_cpp.LoopEntanglementResult.html.md#pylimer_tools_cpp.LoopEntanglementResult) ready for
[`MEHPSimulator`](../api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator).

See [Topological Loop-Catenation Entanglement Detection vs. PDMS Parameters](structure_analysis/plot_loop_entanglement_detection_pdms.html.md)
for geometric motif verification and a quantitative comparison against realistic
PDMS entanglement densities and shear moduli.

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->

## Trajectory Analysis

`pylimer-tools` provides streaming tools for analyzing molecular dynamics trajectories of polymer networks and melts via [`UniverseSequence`](../api/pylimer_tools_cpp.UniverseSequence.html.md#pylimer_tools_cpp.UniverseSequence) and [`Universe`](../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe).

- **Trajectory Analysis** (`plot_trajectory_analysis.py`): Compute mean-square displacement (MSD) with `compute_msd_for_atoms` and track radius of gyration $R_g(t)$ via lazy frame iteration (including a corrected `tidynamics` reference snippet).
- **Strand Vector Autocorrelation & Pair Distances** (`plot_bond_vector_autocorrelation.py`): Separate interior from PBC-wrapping bonded pairs and compute vector autocorrelations, unwrapped end-to-end vectors, and bond-length distributions with `compute_distance_autocorrelation_from_to`, `compute_vector_from_to_atoms`, and `compute_distance_from_to_atoms`.
- **Multi-Tau Autocorrelation** (`plot_multi_tau_correlator.py`): Accumulate the autocorrelation of a scalar signal on the fly with [`Correlator`](../api/pylimer_tools_cpp.Correlator.html.md#pylimer_tools_cpp.Correlator).

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->
