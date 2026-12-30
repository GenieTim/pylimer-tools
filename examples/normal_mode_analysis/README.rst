Normal Mode Analysis
--------------------

``pylimer-tools`` provides a normal mode analysis (NMA) implementation to predict the loss and storage modulus of polymer networks 
as published in :cite:t:`gusev_molecular_2024`. 
This is useful for understanding the viscoelastic properties of the network.
The corresponding class is :class:`~pylimer_tools_cpp.NormalModeAnalyzer`.

Available Examples
~~~~~~~~~~~~~~~~~~

- :doc:`/auto_examples/normal_mode_analysis/plot_normal_mode_analysis` — Introductory
  comparison of exact eigenvalue decomposition against approximate spectral solvers
  (:class:`~pylimer_tools_cpp.KPMConfig`, :class:`~pylimer_tools_cpp.SLQConfig`,
  and :class:`~pylimer_tools_cpp.HybridConfig`) on a sample polymer network.
- :doc:`/auto_examples/normal_mode_analysis/plot_kpm_vs_exact_pdms` — Large-scale
  comparison of KPM, SLQ, and Hybrid approximations against full eigenvalue
  decomposition across chain length, cross-link conversion, stoichiometry, and
  RVE box size for realistic PDMS networks with on-demand entanglement sampling.
- :doc:`/auto_examples/normal_mode_analysis/plot_kpm_limitations_and_hybrid` — Analysis
  of KPM low-frequency failure modes near percolation and in dangling-brush
  topologies (Jackson-kernel smearing and eigenvector localization), recovery via
  :class:`~pylimer_tools_cpp.HybridConfig`, and the physics boundary between NMA
  and :class:`~pylimer_tools_cpp.MEHPSimulator`.
- :doc:`/auto_examples/normal_mode_analysis/plot_topology_eigenvalues_viscoelasticity` —
  Quantitative factor decomposition of :math:`G_{\text{eq}}`, :math:`G'(\omega)`,
  and :math:`G''(\omega)` (entanglements, loops, dangling/free chains, and
  strand-length distribution), ensemble correlations between normal mode eigenvalues
  and topological descriptors, and mode-resolved eigenvector participation across
  the spectrum.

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
  automatically uses CPU for smaller networks to avoid GPU launch overhead and dispatches
  to Metal for larger networks: from :math:`N = 10000` nodes with 12 or more CPU threads,
  down to :math:`N = 3000` with up to 3 threads (e.g. in worker processes). Pass
  ``backend=ComputeBackend.METAL`` to force Metal for any network size.

AMG-Preconditioned LOBPCG and Accelerate Sparse Solvers
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* **``NormalModeSolver.AMG_LOBPCG``:** Computes the lowest normal modes of large sparse
  Laplacians using Smoothed-Aggregation AMG preconditioned block LOBPCG in ``float64``,
  handling disconnected components and analytical constant zero modes directly. With
  ``NormalModeSolver.AUTO``, sparse eigenvalue requests dispatch automatically to
  ``AMG_LOBPCG`` when ``N > 5000``, ``num_modes <= 256``, and
  ``num_modes < N / 4`` (``nrOfEigenvalues`` in C++; applies regardless of whether
  eigenvectors are requested).
* **Apple Accelerate:** On macOS, sparse shift-invert solves in Spectra leverage
  Apple's Accelerate framework (``AccelerateLLT`` / ``AccelerateLDLT``); the
  DCT-III transforms in KPM use Eigen's FFT.
