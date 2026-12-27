Dissipative Particle Dynamics (DPD) Simulations
-----------------------------------------------

``pylimer-tools`` provides a framework for simulating coarse-grained polymer melts
and networks using Dissipative Particle Dynamics (DPD) with slip-springs,
dynamic crosslinking, and finite-strain box deformations.
The implementation is based on :cite:t:`groot_dissipative_1997`,
:cite:t:`langeloth_recovering_2013`, :cite:t:`schneider_simulation_2021`, and
:cite:t:`schneider_entanglements_2023`. :ref:`dpd_reference_procedures` lists how to
configure the simulator for the procedures of these and other reference papers
(:cite:t:`nikunen_reptational_2007`, :cite:t:`masubuchi_multichain_2016`).

Refer to the full documentation of the DPD simulator in the
:class:`~pylimer_tools_cpp.DPDSimulator` class for more details.

Available Examples
~~~~~~~~~~~~~~~~~~

- :doc:`/auto_examples/dpd_simulations/plot_dpd_groot_warren_validation` —
  Temperature control against the time step, the equation of state, and a
  demixing A/B fluid with per-type repulsions
  (:meth:`~pylimer_tools_cpp.DPDSimulator.config_pair_a`), as in
  :cite:t:`groot_dissipative_1997`.
- :doc:`/auto_examples/dpd_simulations/plot_dpd_nikunen_bond_rest_length` —
  Stiff bonds with a rest length
  (:meth:`~pylimer_tools_cpp.DPDSimulator.config_bond_rest_length`) that make
  chains uncrossable for strong repulsions, reproducing the bond-length statistics of
  :cite:t:`nikunen_reptational_2007`.
- :doc:`/auto_examples/dpd_simulations/plot_dpd_simulation` — Introductory
  DPD slip-spring melt walkthrough configuring step and block-averaged
  thermodynamic/stress outputs and plotting diagonal stress components,
  temperature, and pressure.
- :doc:`/auto_examples/dpd_simulations/plot_dpd_slipspring_rheology` — Multi-scale
  comparison of shear stress relaxation :math:`G(t)` across equilibrium
  Green–Kubo (:class:`~pylimer_tools_cpp.Correlator`), uniaxial step/ramp
  deformation, and static-graph Normal Mode Analysis / MEHP force balance for
  entangled melts and crosslinked :math:`f=4` networks.
- :doc:`/auto_examples/dpd_simulations/plot_dpd_dynamic_curing_vs_mc` —
  Comparison of in-situ DPD dynamic crosslinking
  (:meth:`~pylimer_tools_cpp.DPDSimulator.config_bond_formation`) against
  instantaneous Monte Carlo synthesis (:class:`~pylimer_tools_cpp.MCUniverseGenerator`)
  across curing kinetics, loop spectra, crosslink homogeneity, strand
  conformations, MEHP shear moduli, and OpenMP RNG determinism.
- :doc:`/auto_examples/dpd_simulations/plot_dpd_shear_deformation` — Simple
  shear (:math:`\gamma = 1.0 > 0.5`) and combined :math:`(xy, xz)` triclinic
  box deformations using exact Voronoi minimum-image PBC and LLL-reduced
  neighbour lists, with Poynting normal stress :math:`N_1(t)` and cross-validation
  against uniaxial DPD and MEHP.
