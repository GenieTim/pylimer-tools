<a id="sphx-glr-auto-examples-rouse-simulations"></a>

# Rouse & Brownian Dynamics Simulations

pylimer-tools provides an implicit time-stepping Rouse and Brownian dynamics
simulator for polymer chains and general Hookean spring networks via
[`RouseBrownianSimulator`](../../api/pylimer_tools_cpp.RouseBrownianSimulator.html.md#pylimer_tools_cpp.RouseBrownianSimulator), returning dynamical observables
in [`RouseSimulationResult`](../../api/pylimer_tools_cpp.RouseSimulationResult.html.md#pylimer_tools_cpp.RouseSimulationResult).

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
through [`RouseSolverType`](../../api/pylimer_tools_cpp.RouseSolverType.html.md#pylimer_tools_cpp.RouseSolverType) (direct sparse LDLT, direct sparse
LLT, or iterative Conjugate Gradient; by default, it is chosen automatically).

See:

- [Rouse & Brownian Dynamics Simulation](plot_rouse_brownian_simulation.html.md) for
  deterministic normal-mode relaxation, linear solver comparison, external-force
  drift and creep/recoil, and stochastic Rouse MSD and end-to-end relaxation dynamics
  (including multi-tau analysis with [`Correlator`](../../api/pylimer_tools_cpp.Correlator.html.md#pylimer_tools_cpp.Correlator)).
- [Polymer Architectures & Resistance-Fluctuation Duality in Rouse Dynamics](plot_rouse_topologies_and_resistance.html.md) for
  dynamics across linear, ring, star, complete, and weighted topologies and the exact
  fluctuation-resistance duality connecting [`RouseBrownianSimulator`](../../api/pylimer_tools_cpp.RouseBrownianSimulator.html.md#pylimer_tools_cpp.RouseBrownianSimulator)
  and [`ResistanceDistanceAnalysis`](../../api/pylimer_tools_cpp.ResistanceDistanceAnalysis.html.md#pylimer_tools_cpp.ResistanceDistanceAnalysis).

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->
