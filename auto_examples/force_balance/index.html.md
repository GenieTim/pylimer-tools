<a id="sphx-glr-auto-examples-force-balance"></a>

# Force Balance & MEHP

pylimer-tools provides a unified implementation of the Force Balance [[BG25](../../acknowledgements.html.md#id12)], Maximum Entropy Homogenization Procedure (MEHP) [[Gus19](../../acknowledgements.html.md#id8)] to reduce polymer networks to their minimum energy, maximum entropy homogenized state.
This is useful for predicting the (phantom) equilibrium shear modulus of the network.

The unified architecture coordinates a canonical [`MEHPNetwork`](../../api/pylimer_tools_cpp.MEHPNetwork.html.md#pylimer_tools_cpp.MEHPNetwork) (supporting phantom networks, fixed merged entanglement links via [`MERGED_LINKS`](../../api/pylimer_tools_cpp.EntanglementMode.html.md#pylimer_tools_cpp.EntanglementMode.MERGED_LINKS), and compliant coupling springs via [`SPRING`](../../api/pylimer_tools_cpp.EntanglementMode.html.md#pylimer_tools_cpp.EntanglementMode.SPRING)), a stateless [`MEHPForceEvaluator`](../../api/pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator) ([`HookeanForceEvaluator`](../../api/pylimer_tools_cpp.HookeanForceEvaluator.html.md#pylimer_tools_cpp.HookeanForceEvaluator), [`NonGaussianSpringForceEvaluator`](../../api/pylimer_tools_cpp.NonGaussianSpringForceEvaluator.html.md#pylimer_tools_cpp.NonGaussianSpringForceEvaluator), or custom Python subclasses), and interchangeable [`MEHPSolver`](../../api/pylimer_tools_cpp.MEHPSolver.html.md#pylimer_tools_cpp.MEHPSolver) strategies inside [`MEHPSimulator`](../../api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator):

- [`LinearSystemMEHPSolver`](../../api/pylimer_tools_cpp.LinearSystemMEHPSolver.html.md#pylimer_tools_cpp.LinearSystemMEHPSolver) ([`MEHPLinearSolverConfig`](../../api/pylimer_tools_cpp.MEHPLinearSolverConfig.html.md#pylimer_tools_cpp.MEHPLinearSolverConfig)): The fastest solver for linear Hookean networks with fixed entanglement links ([`FIXED`](../../api/pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode.FIXED)) or springs, assembling and solving a sparse graph-Laplacian linear system (including [`AMG_PCG`](../../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.AMG_PCG) aggregation-based Algebraic Multigrid PCG, and optional GPU Metal acceleration via [`METAL_CG`](../../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.METAL_CG)).
- [`SlipLinkRelaxationSolver`](../../api/pylimer_tools_cpp.SlipLinkRelaxationSolver.html.md#pylimer_tools_cpp.SlipLinkRelaxationSolver) ([`MEHPSlipLinkSolverConfig`](../../api/pylimer_tools_cpp.MEHPSlipLinkSolverConfig.html.md#pylimer_tools_cpp.MEHPSlipLinkSolverConfig)): An iterative alternating coordinate and contour-partition relaxation solver for Hookean networks that supports dynamic contour slipping ([`SLIDING`](../../api/pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode.SLIDING)) and slip-link swapping as well as fixed links ([`FIXED`](../../api/pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode.FIXED)). Supports [`SlipLinkRelaxationMethod`](../../api/pylimer_tools_cpp.SlipLinkRelaxationMethod.html.md#pylimer_tools_cpp.SlipLinkRelaxationMethod) choices: [`GAUSS_SEIDEL`](../../api/pylimer_tools_cpp.SlipLinkRelaxationMethod.html.md#pylimer_tools_cpp.SlipLinkRelaxationMethod.GAUSS_SEIDEL) (default), [`ANDERSON_ACCELERATED`](../../api/pylimer_tools_cpp.SlipLinkRelaxationMethod.html.md#pylimer_tools_cpp.SlipLinkRelaxationMethod.ANDERSON_ACCELERATED) (DIIS fixed-point acceleration), and [`ALTERNATING_AMG`](../../api/pylimer_tools_cpp.SlipLinkRelaxationMethod.html.md#pylimer_tools_cpp.SlipLinkRelaxationMethod.ALTERNATING_AMG) (alternating global SA-AMG coordinate solves and closed-form partition updates).
- [`NonlinearOptimizationSolver`](../../api/pylimer_tools_cpp.NonlinearOptimizationSolver.html.md#pylimer_tools_cpp.NonlinearOptimizationSolver) ([`MEHPNonlinearSolverConfig`](../../api/pylimer_tools_cpp.MEHPNonlinearSolverConfig.html.md#pylimer_tools_cpp.MEHPNonlinearSolverConfig)): A general energy minimization solver supporting linear and non-linear constitutive force potentials (e.g., [`NonGaussianSpringForceEvaluator`](../../api/pylimer_tools_cpp.NonGaussianSpringForceEvaluator.html.md#pylimer_tools_cpp.NonGaussianSpringForceEvaluator) or custom Python [`MEHPForceEvaluator`](../../api/pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator) subclasses) on phantom and fixed-entanglement networks via [`NonlinearSolverAlgorithm`](../../api/pylimer_tools_cpp.NonlinearSolverAlgorithm.html.md#pylimer_tools_cpp.NonlinearSolverAlgorithm): `.NEWTON_CG` (default, matrix-free $3\times 3$ block-Jacobi preconditioned Newton-CG) or one of the NLopt algorithms.

#### NOTE
**When to use** [`METAL_CG`](../../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.METAL_CG) **(Apple Silicon GPU):**
`SLESolver.METAL_CG` is beneficial for large 3D polymer networks
($N_{\text{links}} \gtrsim 15{,}000\text{--}30{,}000$) at moderate
tolerances (`residual_reduction >= 1e-6`), delivering ~1.4x–3.3x speedup
over CPU [`CONJUGATE_GRADIENT`](../../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.CONJUGATE_GRADIENT) via
`float32` 3D-block Jacobi-preconditioned Conjugate Gradient. For smaller
networks or tighter tolerances (`< 1e-6`), CPU
[`CONJUGATE_GRADIENT`](../../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.CONJUGATE_GRADIENT) (or
[`ACCELERATE_LDLT`](../../api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.ACCELERATE_LDLT) on small/medium
networks) is recommended; `METAL_CG` automatically polishes in CPU
`float64` if the `float32` residual floor is insufficient.

## Sampling Entanglements

Entanglements can be sampled in two ways:

1. **On-demand bounding-box sampling** (default): Computes per-strand bounding boxes and regenerates candidate strand beads on demand, matching discrete bead-level fidelity with ~74% lower peak total RSS (~87% lower net memory above the Python baseline at ~757k beads).
2. **Discrete full-universe sampling**: Directly on explicit bead coordinates in a [`Universe`](../../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe).

Both methods support [`EntanglementFilteringMode`](../../api/pylimer_tools_cpp.EntanglementFilteringMode.html.md#pylimer_tools_cpp.EntanglementFilteringMode) for topological leaf peeling of dangling and soluble fractions.

See:

- [Force Balance](plot_force_balance.html.md) for an introductory walkthrough of loading a network, sampling static entanglement links, relaxing forces with [`LinearSystemMEHPSolver`](../../api/pylimer_tools_cpp.LinearSystemMEHPSolver.html.md#pylimer_tools_cpp.LinearSystemMEHPSolver), and decomposing directional moduli against the phantom baseline,
- [MEHP Force Relaxation](plot_force_relaxation.html.md) for using interchangeable [`MEHPForceEvaluator`](../../api/pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator) models (Hookean, inverse-Langevin, and custom Python evaluators) and solver strategies inside [`MEHPSimulator`](../../api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator),
- [Deformation Experiment](plot_fb_deformation_exp.html.md) for measuring the shear modulus via uniaxial deformation and Cauchy deviatoric stress as an alternative to equilibrium $\Gamma$ factors,
- [Entanglement Sampling](plot_entanglement_sampling_comparison.html.md) for a detailed benchmark and comparison of discrete vs. on-demand sampling methods,
- [Entanglement Models](plot_entanglement_link_vs_spring.html.md) for the difference between modeling entanglements as rigid merged links ([`MERGED_LINKS`](../../api/pylimer_tools_cpp.EntanglementMode.html.md#pylimer_tools_cpp.EntanglementMode.MERGED_LINKS)) versus compliant Hookean springs ([`SPRING`](../../api/pylimer_tools_cpp.EntanglementMode.html.md#pylimer_tools_cpp.EntanglementMode.SPRING)),
- [Slipping vs. Fixed Links](plot_slipping_vs_fixed_links.html.md) for a comparison of dynamic contour slipping ([`SLIDING`](../../api/pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode.SLIDING)) versus fixed entanglement links ([`FIXED`](../../api/pylimer_tools_cpp.SlipMode.html.md#pylimer_tools_cpp.SlipMode.FIXED)) using [`SlipLinkRelaxationSolver`](../../api/pylimer_tools_cpp.SlipLinkRelaxationSolver.html.md#pylimer_tools_cpp.SlipLinkRelaxationSolver),
- [Inactive Removal & Sampling](plot_inactive_removal_and_sampling.html.md) for the removal of inactive strands/entanglements via [`StructureSimplificationMode`](../../api/pylimer_tools_cpp.StructureSimplificationMode.html.md#pylimer_tools_cpp.StructureSimplificationMode) and the impact of pre-filtering dangling chains during entanglement sampling,
- [Polydispersity Study](plot_polydispersity_study.html.md) for the effect of precursor strand length polydispersity on equilibrium shear modulus and defect fractions,
- [Sampling Cut-Off Effect](plot_sampling_cutoff_effect.html.md) for the effect of the entanglement link sampling cut-off distance on the equilibrium shear modulus, investigating pre-strain distortions, link vs. spring representations, and interactions with strand length $N$, conversion $p$, and stoichiometric imbalance $r$,
- [Same-Strand Cut-Off](plot_same_strand_cutoff.html.md) for the effect of entanglements between beads of the same strand, and of the `same_strand_cutoff` that excludes them, on $G_{\mathrm{eq}}$, $G'$ and $G''$,
- [Representative Volume](plot_representative_volume_pdms.html.md) for a representative volume element (RVE) study of realistic PDMS networks across chain length $N$, conversion $p$, stoichiometric imbalance $r$, and ensemble sample count,
- [MMT vs. MEHP](plot_mmt_vs_mehp_gelation_and_loops.html.md) for comparing Miller–Macosko theory (MMT) with 3D spatial MC + MEHP across the gelation threshold, stoichiometric imbalance, and dilution-induced intramolecular loop regimes,
- [Finite Extensibility](plot_finite_extensibility_deformation.html.md) for large-strain stiffening and lock-up regularization using [`NonGaussianSpringForceEvaluator`](../../api/pylimer_tools_cpp.NonGaussianSpringForceEvaluator.html.md#pylimer_tools_cpp.NonGaussianSpringForceEvaluator) and custom regularized evaluators on unimodal vs. bimodal PDMS networks,
- [Coarse-Graining](plot_multichemistry_and_coarse_graining.html.md) for universal $M_c / M_e$ crossover scaling across five polymer chemistries and coarse-graining invariance across `GAUSSIAN`, `KUHN`, and `KG_LJ` parameterizations,
- [Triclinic Deformations](plot_general_deformation_modes.html.md) for general 3D triclinic and affine deformations, large-strain simple shear and Poynting normal stresses, sliding vs. fixed entanglement links, and $SO(3)$ material frame objectivity, and
- [Literature Comparison](plot_literature_comparison.html.md) for the accuracy and run time of the predictions for 190 PDMS networks with a modulus reported in the experimental and molecular dynamics literature.

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->
