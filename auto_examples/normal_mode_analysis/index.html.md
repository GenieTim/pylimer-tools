<a id="sphx-glr-auto-examples-normal-mode-analysis"></a>

# Normal Mode Analysis

`pylimer-tools` provides a normal mode analysis (NMA) implementation to predict the loss and storage modulus of polymer networks
as published in Gusev and Bernhard [[GB24](../../acknowledgements.html.md#id7)].
This is useful for understanding the viscoelastic properties of the network.
The corresponding class is [`NormalModeAnalyzer`](../../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer).

## Available Examples

- [Normal Mode Analysis (NMA)](plot_normal_mode_analysis.html.md) — Introductory
  comparison of exact eigenvalue decomposition against approximate spectral solvers
  ([`KPMConfig`](../../api/pylimer_tools_cpp.KPMConfig.html.md#pylimer_tools_cpp.KPMConfig), [`SLQConfig`](../../api/pylimer_tools_cpp.SLQConfig.html.md#pylimer_tools_cpp.SLQConfig),
  and [`HybridConfig`](../../api/pylimer_tools_cpp.HybridConfig.html.md#pylimer_tools_cpp.HybridConfig)) on a sample polymer network.
- [KPM, SLQ & Hybrid vs. Full Eigenvalue Normal Mode Analysis for PDMS Networks](plot_kpm_vs_exact_pdms.html.md) — Large-scale
  comparison of KPM, SLQ, and Hybrid approximations against full eigenvalue
  decomposition across chain length, cross-link conversion, stoichiometry, and
  RVE box size for realistic PDMS networks with on-demand entanglement sampling.
- [When KPM Fails in Normal Mode Analysis: Percolation, Dangling Modes & HybridConfig](plot_kpm_limitations_and_hybrid.html.md) — Analysis
  of KPM low-frequency failure modes near percolation and in dangling-brush
  topologies (Jackson-kernel smearing and eigenvector localization), recovery via
  [`HybridConfig`](../../api/pylimer_tools_cpp.HybridConfig.html.md#pylimer_tools_cpp.HybridConfig), and the physics boundary between NMA
  and [`MEHPSimulator`](../../api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator).
- [Topological Drivers of Viscoelasticity and Normal Mode Eigenvalue Correlations](plot_topology_eigenvalues_viscoelasticity.html.md) —
  Quantitative factor decomposition of $G_{\text{eq}}$, $G'(\omega)$,
  and $G''(\omega)$ (entanglements, loops, dangling/free chains, and
  strand-length distribution), ensemble correlations between normal mode eigenvalues
  and topological descriptors, and mode-resolved eigenvector participation across
  the spectrum.

## Metal GPU Acceleration for KPM and SLQ

On Apple Silicon, both KPM ([`chebyshev_moments()`](../../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer.chebyshev_moments),
[`density_of_states()`](../../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer.density_of_states), and
[`solve_approx()`](../../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer.solve_approx) with [`KPMConfig`](../../api/pylimer_tools_cpp.KPMConfig.html.md#pylimer_tools_cpp.KPMConfig))
and SLQ ([`solve_approx()`](../../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer.solve_approx) with
[`SLQConfig`](../../api/pylimer_tools_cpp.SLQConfig.html.md#pylimer_tools_cpp.SLQConfig)) support Metal GPU acceleration.

* **Performance:** KPM uses the Chebyshev product identity
  ($T_{2k}(x) = 2 T_k(x)^2 - 1$, $T_{2k+1}(x) = 2 T_k(x) T_{k+1}(x) - T_1(x)$)
  to evaluate $M$ moments in $\lfloor M/2 \rfloor$ SpMM steps, followed by an
  $O(Q \log Q)$ DCT-III quadrature reconstruction. Metal SLQ runs batched Lanczos
  iterations on the GPU with `float64` tridiagonal eigensolve on the CPU.
* **Precision:** Metal compute kernels execute in `float32` precision (using two-level
  `simd_sum` reductions with `float64` CPU accumulation for KPM moments and tridiagonal
  eigensolves), resulting in differences well below stochastic trace estimation variance.
* **Automatic backend selection:** `ComputeBackend.AUTO` (the default in
  [`KPMConfig`](../../api/pylimer_tools_cpp.KPMConfig.html.md#pylimer_tools_cpp.KPMConfig) and [`SLQConfig`](../../api/pylimer_tools_cpp.SLQConfig.html.md#pylimer_tools_cpp.SLQConfig))
  automatically uses CPU for smaller networks ($N < 3000$) to avoid GPU launch
  overhead and dispatches to Metal for larger networks ($N \ge 3000$). Pass
  `backend=ComputeBackend.METAL` to force Metal for any network size.

## AMG-Preconditioned LOBPCG and Accelerate Sparse Solvers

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
