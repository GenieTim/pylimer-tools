Force Balance & MEHP
--------------------

pylimer-tools provides a unified implementation of the Force Balance :cite:p:`bernhard_phantom_2025`, Maximum Entropy Homogenization Procedure (MEHP) :cite:p:`gusev_numerical_2019` to reduce polymer networks to their minimum energy, maximum entropy homogenized state. 
This is useful for predicting the (phantom) equilibrium shear modulus of the network.

The unified architecture coordinates a canonical :class:`~pylimer_tools_cpp.MEHPNetwork` (supporting phantom networks, fixed merged entanglement links via :attr:`~pylimer_tools_cpp.EntanglementMode.MERGED_LINKS`, and compliant coupling springs via :attr:`~pylimer_tools_cpp.EntanglementMode.SPRING`), a stateless :class:`~pylimer_tools_cpp.MEHPForceEvaluator` (:class:`~pylimer_tools_cpp.HookeanForceEvaluator`, :class:`~pylimer_tools_cpp.NonGaussianSpringForceEvaluator`, or custom Python subclasses), and interchangeable :class:`~pylimer_tools_cpp.MEHPSolver` strategies inside :class:`~pylimer_tools_cpp.MEHPSimulator`:

- :class:`~pylimer_tools_cpp.LinearSystemMEHPSolver` (:class:`~pylimer_tools_cpp.MEHPLinearSolverConfig`): The fastest solver for linear Hookean networks with fixed entanglement links (:attr:`~pylimer_tools_cpp.SlipMode.FIXED`) or springs, assembling and solving a sparse graph-Laplacian linear system (including :attr:`~pylimer_tools_cpp.SLESolver.AMG_PCG` aggregation-based Algebraic Multigrid PCG, and optional GPU Metal acceleration via :attr:`~pylimer_tools_cpp.SLESolver.METAL_CG`).
- :class:`~pylimer_tools_cpp.SlipLinkRelaxationSolver` (:class:`~pylimer_tools_cpp.MEHPSlipLinkSolverConfig`): An iterative alternating coordinate and contour-partition relaxation solver for Hookean networks that supports dynamic contour slipping (:attr:`~pylimer_tools_cpp.SlipMode.SLIDING`) and slip-link swapping as well as fixed links (:attr:`~pylimer_tools_cpp.SlipMode.FIXED`). Supports :class:`~pylimer_tools_cpp.SlipLinkRelaxationMethod` choices: :attr:`~pylimer_tools_cpp.SlipLinkRelaxationMethod.GAUSS_SEIDEL` (default), :attr:`~pylimer_tools_cpp.SlipLinkRelaxationMethod.ANDERSON_ACCELERATED` (DIIS fixed-point acceleration), and :attr:`~pylimer_tools_cpp.SlipLinkRelaxationMethod.ALTERNATING_AMG` (alternating global SA-AMG coordinate solves and closed-form partition updates).
- :class:`~pylimer_tools_cpp.NonlinearOptimizationSolver` (:class:`~pylimer_tools_cpp.MEHPNonlinearSolverConfig`): A general energy minimization solver supporting linear and non-linear constitutive force potentials (e.g., :class:`~pylimer_tools_cpp.NonGaussianSpringForceEvaluator` or custom Python :class:`~pylimer_tools_cpp.MEHPForceEvaluator` subclasses) on phantom and fixed-entanglement networks via :class:`~pylimer_tools_cpp.NonlinearSolverAlgorithm`: ``.NEWTON_CG`` (default, matrix-free :math:`3\times 3` block-Jacobi preconditioned Newton-CG) or one of the NLopt algorithms.

.. note::

   **When to use** :attr:`~pylimer_tools_cpp.SLESolver.METAL_CG` **(Apple Silicon GPU):**
   ``SLESolver.METAL_CG`` is beneficial for large 3D polymer networks
   (:math:`N_{\text{links}} \gtrsim 15{,}000\text{--}30{,}000`) at moderate
   tolerances (``residual_reduction >= 1e-6``), delivering ~1.4x–3.3x speedup
   over CPU :attr:`~pylimer_tools_cpp.SLESolver.CONJUGATE_GRADIENT` via
   ``float32`` 3D-block Jacobi-preconditioned Conjugate Gradient. For smaller
   networks or tighter tolerances (``< 1e-6``), CPU
   :attr:`~pylimer_tools_cpp.SLESolver.CONJUGATE_GRADIENT` (or
   :attr:`~pylimer_tools_cpp.SLESolver.ACCELERATE_LDLT` on small/medium
   networks) is recommended; ``METAL_CG`` automatically polishes in CPU
   ``float64`` if the ``float32`` residual floor is insufficient.

Sampling Entanglements
~~~~~~~~~~~~~~~~~~~~~~

Entanglements can be sampled in two ways:

1. **On-demand bounding-box sampling** (default): Computes per-strand bounding boxes and regenerates candidate strand beads on demand, matching discrete bead-level fidelity with ~74% lower peak total RSS (~87% lower net memory above the Python baseline at ~757k beads).
2. **Discrete full-universe sampling**: Directly on explicit bead coordinates in a :class:`~pylimer_tools_cpp.Universe`.

Both methods support :class:`~pylimer_tools_cpp.EntanglementFilteringMode` for topological leaf peeling of dangling and soluble fractions.

See:

- :doc:`/auto_examples/force_balance/plot_force_balance` for an introductory walkthrough of loading a network, sampling static entanglement links, relaxing forces with :class:`~pylimer_tools_cpp.LinearSystemMEHPSolver`, and decomposing directional moduli against the phantom baseline,
- :doc:`/auto_examples/force_balance/plot_force_relaxation` for using interchangeable :class:`~pylimer_tools_cpp.MEHPForceEvaluator` models (Hookean, inverse-Langevin, and custom Python evaluators) and solver strategies inside :class:`~pylimer_tools_cpp.MEHPSimulator`,
- :doc:`/auto_examples/force_balance/plot_fb_deformation_exp` for measuring the shear modulus via uniaxial deformation and Cauchy deviatoric stress as an alternative to equilibrium :math:`\Gamma` factors,
- :doc:`/auto_examples/force_balance/plot_entanglement_sampling_comparison` for a detailed benchmark and comparison of discrete vs. on-demand sampling methods,
- :doc:`/auto_examples/force_balance/plot_entanglement_link_vs_spring` for the difference between modeling entanglements as rigid merged links (:attr:`~pylimer_tools_cpp.EntanglementMode.MERGED_LINKS`) versus compliant Hookean springs (:attr:`~pylimer_tools_cpp.EntanglementMode.SPRING`),
- :doc:`/auto_examples/force_balance/plot_slipping_vs_fixed_links` for a comparison of dynamic contour slipping (:attr:`~pylimer_tools_cpp.SlipMode.SLIDING`) versus fixed entanglement links (:attr:`~pylimer_tools_cpp.SlipMode.FIXED`) using :class:`~pylimer_tools_cpp.SlipLinkRelaxationSolver`,
- :doc:`/auto_examples/force_balance/plot_inactive_removal_and_sampling` for the removal of inactive strands/entanglements via :class:`~pylimer_tools_cpp.StructureSimplificationMode` and the impact of pre-filtering dangling chains during entanglement sampling,
- :doc:`/auto_examples/force_balance/plot_polydispersity_study` for the effect of precursor strand length polydispersity on equilibrium shear modulus and defect fractions,
- :doc:`/auto_examples/force_balance/plot_sampling_cutoff_effect` for the effect of the entanglement link sampling cut-off distance on the equilibrium shear modulus, investigating pre-strain distortions, link vs. spring representations, and interactions with strand length :math:`N`, conversion :math:`p`, and stoichiometric imbalance :math:`r`,
- :doc:`/auto_examples/force_balance/plot_same_strand_cutoff` for the effect of entanglements between beads of the same strand, and of the ``same_strand_cutoff`` that excludes them, on :math:`G_{\mathrm{eq}}`, :math:`G'` and :math:`G''`,
- :doc:`/auto_examples/force_balance/plot_representative_volume_pdms` for a representative volume element (RVE) study of realistic PDMS networks across chain length :math:`N`, conversion :math:`p`, stoichiometric imbalance :math:`r`, and ensemble sample count,
- :doc:`/auto_examples/force_balance/plot_mmt_vs_mehp_gelation_and_loops` for comparing Miller–Macosko theory (MMT) with 3D spatial MC + MEHP across the gelation threshold, stoichiometric imbalance, and dilution-induced intramolecular loop regimes,
- :doc:`/auto_examples/force_balance/plot_finite_extensibility_deformation` for large-strain stiffening and lock-up regularization using :class:`~pylimer_tools_cpp.NonGaussianSpringForceEvaluator` and custom regularized evaluators on unimodal vs. bimodal PDMS networks,
- :doc:`/auto_examples/force_balance/plot_multichemistry_and_coarse_graining` for universal :math:`M_c / M_e` crossover scaling across five polymer chemistries and coarse-graining invariance across ``GAUSSIAN``, ``KUHN``, and ``KG_LJ`` parameterizations,
- :doc:`/auto_examples/force_balance/plot_general_deformation_modes` for general 3D triclinic and affine deformations, large-strain simple shear and Poynting normal stresses, sliding vs. fixed entanglement links, and :math:`SO(3)` material frame objectivity, and
- :doc:`/auto_examples/force_balance/plot_literature_comparison` for the accuracy and run time of the predictions for 190 PDMS networks with a modulus reported in the experimental and molecular dynamics literature.
