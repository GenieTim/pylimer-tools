<a id="sphx-glr-auto-examples-normal-mode-analysis"></a>

# Normal Mode Analysis

pylimer-tools provides a normal mode analysis (NMA) implementation to predict the loss and storage modulus of polymer networks
as published in Gusev and Bernhard [[GB24](../../acknowledgements.html.md#id7)].
This is useful for understanding the viscoelastic properties of the network.
The corresponding class is [`NormalModeAnalyzer`](../../api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer).

See [KPM vs. Full Eigenvalue Normal Mode Analysis for PDMS Networks](plot_kpm_vs_exact_pdms.html.md) for a large-scale comparison of the Kernel Polynomial Method (KPM)
against full eigenvalue decomposition on realistic PDMS networks generated via Monte Carlo with
on-demand entanglement sampling.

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
  `NormalModeSolver.AUTO` and `num_modes < size`, large sparse systems
  ($N > 5000$) dispatch automatically to `AMG_LOBPCG`.
* **Apple Accelerate:** On macOS, sparse shift-invert solves in Spectra and double-precision
  DCT-III transforms in KPM leverage Apple’s Accelerate framework (`AccelerateLLT` /
  `AccelerateLDLT` and `vDSP`).

<div id='sg-tag-list' class='sphx-glr-tag-list'></div><div class="sphx-glr-thumbnails">
<!-- thumbnail-parent-div-open --><div class="sphx-glr-thumbcontainer" tooltip="This example demonstrates how to use the NormalModeAnalyzer in pylimer-tools to predict the loss and storage modulus of polymer networks using exact eigenvalue solvers or approximate spectral methods (~pylimer_tools_cpp.KPMConfig, SLQConfig, and HybridConfig).">![](auto_examples/normal_mode_analysis/images/thumb/sphx_glr_plot_normal_mode_analysis_thumb.png)

[Normal Mode Analysis (NMA)](plot_normal_mode_analysis.html.md)

  <div class="sphx-glr-thumbnail-title">Normal Mode Analysis (NMA)</div>
</div><div class="sphx-glr-thumbcontainer" tooltip="Normal Mode Analysis (NMA) in NormalModeAnalyzer predicts the linear viscoelastic storage modulus G&#x27;(\\omega) and loss modulus G&#x27;&#x27;(\\omega) of entangled polymer networks from their bead-spring connectivity graph (gusev_molecular_2024). Computing the full eigenvalue spectrum scales as \\mathcal{O}(N_{\\text{atoms}}^3), which quickly becomes prohibitive for realistic representative volume elements (RVEs). The Kernel Polynomial Method (KPM) approximates the spectral density using Chebyshev moments and stochastic trace estimation in \\mathcal{O}(N_{\\text{atoms}}) time.">![](auto_examples/normal_mode_analysis/images/thumb/sphx_glr_plot_kpm_vs_exact_pdms_thumb.png)

[KPM vs. Full Eigenvalue Normal Mode Analysis for PDMS Networks](plot_kpm_vs_exact_pdms.html.md)

  <div class="sphx-glr-thumbnail-title">KPM vs. Full Eigenvalue Normal Mode Analysis for PDMS Networks</div>
</div><div class="sphx-glr-thumbcontainer" tooltip="While the Kernel Polynomial Method (~pylimer_tools_cpp.KPMConfig) reproduces viscoelastic moduli accurately across the transition and Rouse regimes of well-crosslinked polymer networks (plot_kpm_vs_exact_pdms), its Chebyshev expansion has fundamental resolution limits near \\lambda \\to 0 (gusev_molecular_2024). Specifically:">![](auto_examples/normal_mode_analysis/images/thumb/sphx_glr_plot_kpm_limitations_and_hybrid_thumb.png)

[When KPM Fails in Normal Mode Analysis: Percolation, Dangling Modes & HybridConfig](plot_kpm_limitations_and_hybrid.html.md)

  <div class="sphx-glr-thumbnail-title">When KPM Fails in Normal Mode Analysis: Percolation, Dangling Modes & HybridConfig</div>
</div>
<!-- thumbnail-parent-div-close --></div>
