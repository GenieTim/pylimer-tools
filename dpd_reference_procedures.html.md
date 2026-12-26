<a id="dpd-reference-procedures"></a>

# Reproducing Published DPD Procedures

[`DPDSimulator`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator) implements dissipative particle dynamics
(DPD) with optional slip-springs, dynamic bond formation, and box deformation.
This page lists, for each reference paper, how to configure the simulator so that
it follows the procedure described there, and which parts of the paper cannot
(yet) be reproduced.

All papers use reduced units with $k_B T = m = r_c = 1$.
The simulator has the same conventions:

- Pair forces (Groot and Warren [[GW97](acknowledgements.html.md#id26)]):
  $\mathbf{F}^C_{ij} = a_{ij} w(r_{ij}) \hat{\mathbf{r}}_{ij}$,
  $\mathbf{F}^D_{ij} = -\gamma w(r_{ij})^2 (\hat{\mathbf{r}}_{ij} \cdot \mathbf{v}_{ij}) \hat{\mathbf{r}}_{ij}$,
  $\mathbf{F}^R_{ij} = \sigma w(r_{ij}) \theta_{ij} \Delta t^{-1/2} \hat{\mathbf{r}}_{ij}$,
  with $w(r) = 1 - r/r_c$, $\theta_{ij}$ uniformly distributed with
  zero mean and unit variance, and $\sigma^2 = 2 \gamma k_B T$
  ([`config_sigma()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_sigma) sets $\gamma = \sigma^2/2$).
  The cut-off $r_c = 1$ and the bead mass $m = 1$ are fixed.
  Bonded beads also feel the pair forces.
- Bonds and slip-springs are harmonic, $U = \frac{k}{2} (|\mathbf{r}| - r_0)^2$,
  with $k$ from [`config_spring_constant()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_spring_constant).
  The rest length $r_0$ ([`config_bond_rest_length()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_bond_rest_length))
  applies to covalent bonds only; slip-springs always have $r_0 = 0$.
- Time integration uses the modified velocity-Verlet scheme of
  Groot and Warren [[GW97](acknowledgements.html.md#id26)] with parameter $\lambda$
  ([`config_lambda()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_lambda)).
- The stress tensor is reported as the pressure tensor $\mathbf{P} = -\boldsymbol{\sigma}$,
  including the kinetic, bond, slip-spring and pair-force virial contributions. This also
  holds for the output columns of `ComputedDoubleValues.STRESS_XX` etc.: they are positive
  in compression, whereas [`MEHPSimulator`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) writes the Cauchy stress
  $+\boldsymbol{\sigma}$ (positive in tension) to the same columns.
- Changed force-field parameters take effect from the first step of the next
  [`run_simulation()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.run_simulation) on, for which the forces are
  re-evaluated. If bonds or slip-springs change, only their own contribution to the forces is
  exchanged, so that frequent Monte Carlo sequences do not disturb the thermostat.
- Runs with the same seed are reproducible for a fixed number of threads
  ([`set_num_omp_threads()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.set_num_omp_threads)) on the CPU, as each thread has
  its own stream of random numbers. The Metal backend sums in single precision and in varying
  order, i.e., repeated runs diverge slowly.
- Slip-spring Monte Carlo moves use the Metropolis–Hastings criterion at the thermostat
  temperature $k_B T = \sigma^2 / (2\gamma)$, see [Acceptance of slip-spring moves](#dpd-slip-spring-acceptance).
  With $\sigma = \gamma = 0$, there is no thermostat, and the instantaneous kinetic
  temperature is used instead.
  With `with_MC=True`, one MC sequence (one relocation sweep, then
  [`config_num_steps_mc()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_num_steps_mc) shift sweeps) runs
  whenever the global time step is a multiple of
  [`config_num_steps_dpd()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_num_steps_dpd), so that a run may
  be split into several [`run_simulation()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.run_simulation) calls.
- Slip-spring ends only sit on chain beads with one or two covalent bonds that are
  not of the crosslinker type. Free single beads (solvent) never carry slip-springs.

The defaults ($a = 25$, $\sigma = 3$, $\gamma = 4.5$,
$\Delta t = 0.06$, $\lambda = 0.65$, $k = 2$) are those of
Groot and Warren [[GW97](acknowledgements.html.md#id26)] and Langeloth *et al.* [[LMBohmMullerPlathe13](acknowledgements.html.md#id11)].

## Groot & Warren (1997): DPD itself

Groot and Warren [[GW97](acknowledgements.html.md#id26)] set up the force field, integrator, and parameter
mapping used by all later papers.

| Ingredient                                                                      | Configuration                                                                                                         |
|---------------------------------------------------------------------------------|-----------------------------------------------------------------------------------------------------------------------|
| $a = 25$, $\sigma = 3$, $\rho = 3$, $\Delta t = 0.04 \dots 0.06$                | defaults; `config_time_step(dt)`; the density is set by the universe you pass                                         |
| modified velocity-Verlet, $\lambda = 0.5$ or $0.65$                             | `config_lambda(lam)`                                                                                                  |
| temperature control (their Fig. 1)                                              | `get_temperature()` or `ComputedDoubleValues.TEMPERATURE`                                                             |
| equation of state $p = \rho k_B T + \alpha a \rho^2$ (conservative virial only) | `config_pair_virial_contribution(PairVirialContribution.CONSERVATIVE_ONLY)`,<br/>then `ComputedDoubleValues.PRESSURE` |
| Flory–Huggins mapping $a_{ij} \approx a_{ii} + 3.27 \chi_{ij}$ at $\rho = 3$    | `config_a(25)`, `config_pair_a(type_a, type_b, 25 + 3.27 * chi)`                                                      |
| polymer springs $F = C r$ with $C = 2$                                          | `config_spring_constant(2)` (default)                                                                                 |

See [DPD Fundamentals: Reproducing Groot & Warren (1997)](auto_examples/dpd_simulations/plot_dpd_groot_warren_validation.html.md) for the
temperature control, the equation of state, and a demixing A/B fluid.

## Nikunen, Vattulainen & Karttunen (2007): uncrossable chains without slip-springs

Nikunen *et al.* [[NVK07](acknowledgements.html.md#id27)] obtain reptation in plain DPD by making bonds
stiff and short compared to the bead repulsion, such that
$\sqrt{2} r_\mathrm{min} > \ell_\mathrm{max}$ and two bonds cannot cross.
They use bonds $F = k (\ell - r)$ with $\ell = 0.95$ and $k = 2a$,
$\rho = 1$, $\sigma = 3$, $\gamma = 4.5$, and the pairs
$(a, \Delta t) = (50, 0.03), (100, 0.02), (150, 0.015), (200, 0.0125)$.

```python
from pylimer_tools_cpp import DPDSimulator, MCUniverseGenerator

a, n_beads, n_chains = 100.0, 64, 128
L = (n_beads * n_chains / 1.0) ** (1 / 3)  # rho = 1
generator = MCUniverseGenerator(L, L, L)
generator.set_bead_distance(0.95)
generator.add_solvent_chains(n_chains, n_beads, 1)
universe = generator.get_universe()

sim = DPDSimulator(universe, crosslinker_type=2, seed="42")
sim.config_a(a)
sim.config_sigma(3.0)  # gamma = 4.5
sim.config_spring_constant(2 * a)
sim.config_bond_rest_length(0.95)
sim.config_lambda(0.5)
sim.config_time_step(0.02)
sim.run_simulation(n_steps=1_000_000)  # no slip-springs, no MC
```

The paper integrates with DPD-VV, which updates the dissipative forces once more
at the end of each step; the simulator uses the scheme of
Groot and Warren [[GW97](acknowledgements.html.md#id26)], which is equivalent for $\lambda = 0.5$
except for that update. See
[Uncrossable DPD Chains: Reproducing Nikunen et al. (2007)](auto_examples/dpd_simulations/plot_dpd_nikunen_bond_rest_length.html.md) for
the bond-length statistics with and without the rest length.

## Langeloth et al. (2013): slip-springs in a melt

The simulator follows Langeloth *et al.* [[LMBohmMullerPlathe13](acknowledgements.html.md#id11)] by default:

| Ingredient                                                                       | Configuration                                                                                                                                                                                                                                         |
|----------------------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| $a = 25$, $\sigma = 3$, $k = 2$, $\Delta t = 0.06$, $\rho = 3$                   | defaults                                                                                                                                                                                                                                              |
| slip-springs created between beads at $r_c/2 < r \le 2 r_c$                      | `config_slipspring_low_cutoff(0.5)`, `config_slipspring_high_cutoff(2.0)` (defaults);<br/>`create_slip_springs(300)` for 3000 beads ($N_e \approx 5$)                                                                                                 |
| shift move: both ends hop to a random neighbour along the chain, Metropolis test | `config_shift_one_at_a_time(False)`, `config_shift_possibility_empty(True)` (defaults)                                                                                                                                                                |
| a slip-spring collapsing onto one bead is re-created at random                   | `config_slip_spring_collapse_handling(SlipSpringCollapseHandling.RELOCATE_RANDOMLY)` (default)                                                                                                                                                        |
| relocation of slip-springs at chain ends to new chain ends, Metropolis test      | automatic in each MC sequence;<br/>`config_slip_spring_relocation_acceptance(SlipSpringRelocationAcceptance.METROPOLIS)`<br/>for the acceptance rule of the paper, see [Acceptance of slip-spring moves](#dpd-slip-spring-acceptance) |
| 500 DPD steps, then one relocation sweep and 500 shift sweeps                    | `config_num_steps_dpd(500)`, `config_num_steps_mc(500)` (defaults), `run_simulation(n, with_MC=True)`                                                                                                                                                 |

A slip-spring that connects two beads that are already bonded (or already
connected by another slip-spring) exerts no force; its energy still enters the
Monte Carlo acceptance.

## Masubuchi et al. (2016): slip-springs in solution

Masubuchi *et al.* [[MLBohm+16](acknowledgements.html.md#id28)] extend the method to polymer solutions with
explicit single-bead solvent. The DPD part matches the defaults. Their slip-springs
have the stiffness of the bonds ($k = 2$), are captured within
$r_{cs} = 3$, hop one end at a time with a rate of 0.06 per time step, and are
created and destroyed at chain ends in a grand-canonical ensemble with chemical
potential $\nu / k_B T = 0.23$.

The closest configuration:

```python
sim = DPDSimulator(universe, crosslinker_type=99, seed="1")  # no crosslinkers
sim.config_slipspring_low_cutoff(0.0)
sim.config_slipspring_high_cutoff(3.0)
sim.config_shift_one_at_a_time(True)
sim.config_num_steps_mc(1)
sim.config_num_steps_dpd(17)  # about one hop attempt per 1/0.06 steps
n_ss = int(0.32 * universe.get_volume() * polymer_volume_fraction**2)
sim.create_slip_springs(n_ss)
sim.run_simulation(n_steps, with_MC=True)
```

Differences that remain:

- The simulator keeps the number of slip-springs fixed (canonical ensemble, as in
  Langeloth *et al.* [[LMBohmMullerPlathe13](acknowledgements.html.md#id11)]). Choose the number from the paper’s results
  (about 0.32 slip-springs per $r_c^3$ in the melt, scaling roughly with the
  square of the polymer volume fraction); the slip-spring density is an input here,
  not a prediction.
- Hops use the Metropolis instead of the Glauber acceptance rule.
- A slip-spring whose two ends meet on one bead is re-created elsewhere (or the
  move rejected), whereas the paper allows both ends on the same bead.

## Schneider et al. (2021): slip-springs in elastomers

Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](acknowledgements.html.md#id10)] crosslink an equilibrated slip-spring melt
(415 chains of $N = 100$ in a $24^3$ box, $\phi_{SS} = 0.1$) and
stretch the resulting networks uniaxially.

| Ingredient                                                               | Configuration                                                                                                                                                           |
|--------------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| melt with $\phi_{SS} = 0.1$                                              | `create_slip_springs(int(0.1 * n_beads))`, 500/500 MC cadence as above                                                                                                  |
| a shift move that would put both ends on one bead is discarded           | `config_slip_spring_collapse_handling(SlipSpringCollapseHandling.REJECT)`                                                                                               |
| step 1: link each chain end to a random bead of another chain within 1.1 | give the chain ends their own atom type, then<br/>`config_bond_formation(n_ends, {end_type: 2, bead_type: 3}, 1.1, 1, end_type, bead_type, allow_intramolecular=False)` |
| step 2: link random bead pairs of different chains within 1.1            | `config_bond_formation(n_rest, {bead_type: 3, end_type: 3}, 1.1, 1, bead_type, bead_type, allow_intramolecular=False)`                                                  |
| slip-springs avoid crosslinked beads and are trapped in the network      | beads with three bonds are excluded automatically;<br/>`config_allow_relocation_in_network(False)` (default)                                                            |
| single-step affine uniaxial stretch at constant volume                   | `config_box_deformation(Box(L / lam**0.5, L / lam**0.5, L * lam))`, then `run_simulation(0)`                                                                            |
| nominal stress $\sigma_N = \sigma_{zz} - (\sigma_{xx} + \sigma_{yy})/2$  | `-(P_zz - (P_xx + P_yy) / 2)` from `STRESS_XX`, `STRESS_YY`, `STRESS_ZZ`                                                                                                |

Molecules for `allow_intramolecular=False` are the connected components of the
bonds when the simulator is constructed, i.e., the original chains, so step 2 still
forbids links within one chain after step 1 has joined chains together.

<a id="dpd-slip-spring-acceptance"></a>

## Acceptance of slip-spring moves

At fixed bead positions, the slip-springs should sample the canonical distribution
$\pi \propto \exp(-U / k_B T)$ over all pairs of admissible beads. A move from
$x$ to $y$ that is proposed with probability $q(x \to y)$ satisfies
detailed balance if it is accepted with the probability (Metropolis–Hastings)

$$
\min\left(1, \frac{q(y \to x)}{q(x \to y)}
\exp\left(-\frac{U(y) - U(x)}{k_B T}\right)\right).
$$

**Shift.** An end on a bead with two bonds hops to either neighbour with probability 1/2.
With `config_shift_possibility_empty(True)` (default), an end on a chain end hops to its
only neighbour with probability 1/2, too, and stays otherwise. The proposal is then symmetric,
and the ratio is 1. With `False`, it always hops, i.e., $q = 1$ towards the chain
interior and $q = 1/2$ back. The acceptance includes the resulting factor of 1/2 or 2,
respectively, for each of the ends that are moved.

**Relocation.** A slip-spring with an end on one of the $N_e$ chain ends is proposed to
connect a new pair of beads: a chain end $e$ drawn uniformly, and one of the
$n(e)$ admissible beads at a distance $r_\mathrm{low} < r \le r_\mathrm{high}$
from it. The proposal does not depend on the current pair. As a pair $(a, b)$ can be
drawn from either side,

$$
q(a, b) = \frac{1}{N_e} \left(\frac{[a\ \text{is a chain end}]}{n(a)} +
\frac{[b\ \text{is a chain end}]}{n(b)}\right)
$$

if the length of the pair is within the two cut-offs, and $q(a, b) = 0$ otherwise.
The ratio $q(\text{old}) / q(\text{new})$ is not 1: it is larger for a new pair with many
possible partners. In particular, a slip-spring that was stretched beyond
$r_\mathrm{high}$ or contracted below $r_\mathrm{low}$ must not relocate, since
the reverse move can never be proposed.

The Metropolis test of the published procedures omits this ratio. It favours beads with few
possible partners, and depletes the slip-springs outside of the cut-offs. For
$k = 2$, about 12 % of all slip-springs of a melt are shorter than 0.5 or longer than 2 at
equilibrium. Select `SlipSpringRelocationAcceptance.METROPOLIS` to follow the papers
literally.

Two moves have no reverse, whatever the acceptance rule, and violate detailed balance by
construction:

- `SlipSpringCollapseHandling.RELOCATE_RANDOMLY` (default, as published by
  Langeloth *et al.* [[LMBohmMullerPlathe13](acknowledgements.html.md#id11)]) re-creates a slip-spring elsewhere. Use `REJECT`
  for strict detailed balance.
- During crosslinking, a bead may gain a third bond while it carries a slip-spring. The
  slip-spring can leave this bead, along any of its bonds, but not return. Slip-springs on
  beads of the crosslinker type are also relocated; those on other branched beads are only
  shifted.

## Observables

- Temperature, pressure, stress tensor components, and slip-spring statistics:
  [`OutputConfiguration`](api/pylimer_tools_cpp.OutputConfiguration.html.md#pylimer_tools_cpp.OutputConfiguration) with
  [`config_step_output()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_step_output) or
  [`config_average_output()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_average_output).
- Shear stress relaxation modulus $G(t)$ via Green–Kubo:
  [`config_auto_correlator_output()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_auto_correlator_output) on the
  off-diagonal stress components (multi-tau correlator, Ramírez *et al.* [[RamirezSVL10](acknowledgements.html.md#id4)]),
  as in [Multi-Scale Rheology: DPD Slip-Spring Melt vs. Crosslinked Network](auto_examples/dpd_simulations/plot_dpd_slipspring_rheology.html.md).
- Mean squared displacement of selected beads (e.g. the middle beads, $g_1$):
  [`start_measuring_msd_for_atoms()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.start_measuring_msd_for_atoms) and
  `ComputedDoubleValues.MSD`. Centre-of-mass MSDs and Rouse modes are computed from
  the unwrapped coordinates ([`get_coordinates()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.get_coordinates)).
- Radii of gyration, end-to-end vectors, and bond lengths:
  [`get_universe()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.get_universe) with the usual
  [`Universe`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) and [`Molecule`](api/pylimer_tools_cpp.Molecule.html.md#pylimer_tools_cpp.Molecule)
  methods, or [`get_bond_lengths()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.get_bond_lengths).

## Known limitations

- The cut-off radius and bead mass are fixed to 1.
- The random numbers are uniformly distributed (as in Groot and Warren [[GW97](acknowledgements.html.md#id26)]),
  not Gaussian.
- There is no grand-canonical slip-spring ensemble (see Masubuchi et al. above), and
  no DPD-VV integrator (see Nikunen et al. above).
