Normal Mode Analysis
--------------------

pylimer-tools provides a normal mode analysis (NMA) implementation to predict the loss and storage modulus of polymer networks 
as published in :cite:t:`gusev_molecular_2024`. 
This is useful for understanding the viscoelastic properties of the network.
The corresponding class is :class:`~pylimer_tools_cpp.NormalModeAnalyzer`.

See :doc:`/auto_examples/normal_mode_analysis/plot_kpm_vs_exact_pdms` for a large-scale comparison of the Kernel Polynomial Method (KPM)
against full eigenvalue decomposition on realistic PDMS networks generated via Monte Carlo with
on-demand entanglement sampling.

Metal GPU Acceleration for KPM and SLQ
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

On Apple Silicon, both KPM (:meth:`~pylimer_tools_cpp.NormalModeAnalyzer.chebyshev_moments`,
:meth:`~pylimer_tools_cpp.NormalModeAnalyzer.density_of_states`, and
:meth:`~pylimer_tools_cpp.NormalModeAnalyzer.solve_approx` with :class:`~pylimer_tools_cpp.KPMConfig`)
and SLQ (:meth:`~pylimer_tools_cpp.NormalModeAnalyzer.solve_approx` with
:class:`~pylimer_tools_cpp.SLQConfig`) support Metal GPU acceleration.

* **Performance:** KPM uses the Chebyshev product identity
  (:math:`T_{2k}(x) = 2 T_k(x)^2 - 1`, :math:`T_{2k+1}(x) = 2 T_k(x) T_{k+1}(x) - T_1(x)`)
  to evaluate :math:`M` moments in :math:`\lfloor M/2 \rfloor` SpMM steps, followed by an
  :math:`O(Q \log Q)` DCT-III quadrature reconstruction. Metal SLQ runs batched Lanczos
  iterations on the GPU with ``float64`` tridiagonal eigensolve on the CPU.
* **Precision:** Metal compute kernels execute in ``float32`` precision (using two-level
  ``simd_sum`` reductions with ``float64`` CPU accumulation for KPM moments and tridiagonal
  eigensolves), resulting in differences well below stochastic trace estimation variance.
* **Automatic backend selection:** ``ComputeBackend.AUTO`` (the default in
  :class:`~pylimer_tools_cpp.KPMConfig` and :class:`~pylimer_tools_cpp.SLQConfig`)
  automatically uses CPU for smaller networks (:math:`N < 3000`) to avoid GPU launch
  overhead and dispatches to Metal for larger networks (:math:`N \ge 3000`). Pass
  ``backend=ComputeBackend.METAL`` to force Metal for any network size.

AMG-Preconditioned LOBPCG and Accelerate Sparse Solvers
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* **``NormalModeSolver.AMG_LOBPCG``:** Computes the lowest normal modes of large sparse
  Laplacians using Smoothed-Aggregation AMG preconditioned block LOBPCG in ``float64``,
  handling disconnected components and analytical constant zero modes directly. With
  ``NormalModeSolver.AUTO`` and ``num_modes < size``, large sparse systems
  (:math:`N > 5000`) dispatch automatically to ``AMG_LOBPCG``.
* **Apple Accelerate:** On macOS, sparse shift-invert solves in Spectra and double-precision
  DCT-III transforms in KPM leverage Apple's Accelerate framework (``AccelerateLLT`` /
  ``AccelerateLDLT`` and ``vDSP``).
