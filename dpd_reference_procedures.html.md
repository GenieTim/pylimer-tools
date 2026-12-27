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
  with $w(r) = 1 - r/r_c$, random numbers $\theta_{ij}$ with zero mean and
  unit variance, and $\sigma^2 = 2 \gamma k_B T$
  ([`config_sigma()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_sigma) sets $\gamma = \sigma^2/2$).
  $\theta_{ij}$ is uniformly distributed by default, or Gaussian, see
  [`config_random_force_distribution()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_random_force_distribution).
  The cut-off $r_c = 1$ and the bead mass $m = 1$ are fixed.
  Bonded beads also feel the pair forces.
- Bonds and slip-springs are harmonic, $U = \frac{k}{2} (|\mathbf{r}| - r_0)^2$,
  with $k$ from [`config_spring_constant()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_spring_constant).
  The rest length $r_0$ ([`config_bond_rest_length()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_bond_rest_length))
  applies to covalent bonds only; slip-springs always have $r_0 = 0$.
- Time integration uses the modified velocity-Verlet scheme of
  Groot and Warren [[GW97](acknowledgements.html.md#id26)] with parameter $\lambda$
  ([`config_lambda()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_lambda)), or DPD-VV
  ([`config_integrator()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_integrator)), see the section on
  Nikunen et al. below.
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
  This includes step 0, i.e., a new simulator starts with an MC sequence.
- Slip-spring ends only sit on chain beads with one or two covalent bonds that are
  not of the crosslinker type (the constructor argument `crosslinker_type`, `2` by
  default). Free single beads (solvent) never carry slip-springs. If the universe has no
  crosslinkers, pass a type that no bead has: otherwise, beads of type 2 never carry
  slip-springs.

The defaults $a = 25$, $\sigma = 3$, $\gamma = 4.5$ and $k = 2$ are
those of Groot and Warren [[GW97](acknowledgements.html.md#id26)] and Langeloth *et al.* [[LMBohmMullerPlathe13](acknowledgements.html.md#id11)]. The time step
$\Delta t = 0.06$ is that of Langeloth *et al.* [[LMBohmMullerPlathe13](acknowledgements.html.md#id11)], who do not state
$\lambda$. $\lambda = 0.65$ is what Groot and Warren [[GW97](acknowledgements.html.md#id26)] report to allow
for this time step at $\rho = 3$; for their own results, they use $\lambda = 0.5$ with
$\Delta t = 0.04$.

## Groot & Warren (1997): DPD itself

Groot and Warren [[GW97](acknowledgements.html.md#id26)] set up the force field, integrator, and parameter
mapping used by all later papers.

| Ingredient                                                                                                                                                        | Configuration                                                                                                                                                                                                                                                                          |
|-------------------------------------------------------------------------------------------------------------------------------------------------------------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| $a = 25$ at $\rho = 3$, $\sigma = 3$                                                                                                                              | defaults; the density is set by the universe you pass                                                                                                                                                                                                                                  |
| other densities: the compressibility of water requires $a = 75 k_B T / \rho$                                                                                      | e.g. `config_a(15)` for $\rho = 5$                                                                                                                                                                                                                                                     |
| modified velocity-Verlet, $\lambda = 0.5$, $\Delta t = 0.04$ (their<br/>recommendation, used for their results)                                                   | `config_lambda(0.5)`, `config_time_step(0.04)`                                                                                                                                                                                                                                         |
| larger time step: $\lambda = 0.65$, $\Delta t = 0.06$                                                                                                             | defaults                                                                                                                                                                                                                                                                               |
| temperature control (their Fig. 1, at $\rho = 4$)                                                                                                                 | `get_temperature()` or `ComputedDoubleValues.TEMPERATURE`                                                                                                                                                                                                                              |
| equation of state $p = \rho k_B T + \alpha a \rho^2$, $\alpha = 0.101 \pm 0.001$<br/>for $\rho > 2$ (conservative virial only)                                    | `config_pair_virial_contribution(PairVirialContribution.CONSERVATIVE_ONLY)`,<br/>then `ComputedDoubleValues.PRESSURE`                                                                                                                                                                  |
| Flory–Huggins mapping for single beads (their Eq. 24):<br/>$a_{ij} = a_{ii} + 3.50 \chi_{ij}$ at $\rho = 3$,<br/>$a_{ij} = a_{ii} + 1.45 \chi_{ij}$ at $\rho = 5$ | `config_a(25)`, `config_pair_a(type_a, type_b, 25 + 3.50 * chi)`, or<br/>`config_a(15)`, `config_pair_a(type_a, type_b, 15 + 1.45 * chi)`                                                                                                                                              |
| Flory–Huggins mapping for chains (their Eq. 27):<br/>$a_{ij} = a_{ii} + 3.27 \chi_{ij}$ at $\rho = 3$                                                             | `config_a(25)`, `config_pair_a(type_a, type_b, 25 + 3.27 * chi)`                                                                                                                                                                                                                       |
| polymer springs $F = C r$ with $C = 2$                                                                                                                            | `config_spring_constant(2)` (default)                                                                                                                                                                                                                                                  |
| surface tension $\gamma_s$ of two phases separated along $z$ (their Eq. 31)                                                                                       | start from a separated A/B universe; with `CONSERVATIVE_ONLY` (less noise),<br/>$\gamma_s = \frac{L_z}{2} \langle P_{zz} - \frac{1}{2} (P_{xx} + P_{yy}) \rangle$ from<br/>`STRESS_XX`, `STRESS_YY`, `STRESS_ZZ`. The factor 1/2 accounts for the two<br/>interfaces in a periodic box |

The mapping to $\chi$ was fitted to strongly segregated systems. The critical point of
single beads is at $\chi \approx 2.4$ rather than at the mean-field value of 2. For
$\rho = 3$, $\alpha$ is still about 10 % below its limit.
Their absolute pressures at $\rho = 5$ do not agree with their own equation of state, and
should not be used as a reference.

See [DPD Fundamentals: Reproducing Groot & Warren (1997)](auto_examples/dpd_simulations/plot_dpd_groot_warren_validation.html.md) for the
temperature control, the equation of state, and a demixing A/B fluid.

## Nikunen, Vattulainen & Karttunen (2007): uncrossable chains without slip-springs

Nikunen *et al.* [[NVK07](acknowledgements.html.md#id27)] obtain reptation in plain DPD by making bonds
stiff and short compared to the bead repulsion, such that
$\sqrt{2} r_\mathrm{min} > \ell_\mathrm{max}$ and two bonds cannot cross.
They use bonds $F = k (\ell - r)$ with $\ell = 0.95$ and $k = 2a$,
128 chains at $\rho = 1$, $\sigma = 3$, and $\gamma = 4.5$:

|   $a$ |   $k$ |   $\Delta t$ | Regime                                                                        |
|-------|-------|--------------|-------------------------------------------------------------------------------|
|    50 |   100 |       0.03   | chains still cross: Rouse dynamics for all of their chain lengths (up to 256) |
|   100 |   200 |       0.02   | uncrossable: reptation for long chains                                        |
|   150 |   300 |       0.015  | uncrossable                                                                   |
|   200 |   400 |       0.0125 | uncrossable                                                                   |
```python
from pylimer_tools_cpp import (
    DPDIntegrator,
    DPDSimulator,
    MCUniverseGenerator,
    RandomForceDistribution,
)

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
sim.config_integrator(DPDIntegrator.DPD_VV)
sim.config_random_force_distribution(RandomForceDistribution.GAUSSIAN)
sim.config_time_step(0.02)
sim.run_simulation(n_steps=1_000_000)  # equilibration: no slip-springs, no MC
sim.run_simulation(n_steps=10_000_000)  # production
```

- **Integrator.** DPD-VV updates positions and velocities like the scheme of
  Groot and Warren [[GW97](acknowledgements.html.md#id26)] with $\lambda = 0.5$, and then evaluates the dissipative
  forces once more, with the new velocities (Besold *et al.* [[BVKP00](acknowledgements.html.md#id29)]). Only the force
  carried over to the next step differs. This changes the mean temperature by less than 1 %, for a
  second pass over the pairs. `config_lambda(0.5)` with the default integrator is thus a good,
  faster approximation. DPD-VV and Gaussian random numbers are not available on the Metal backend.
- **Box.** The paper requires a box length of at least 1.75 times the mean end-to-end distance.
- **Start.** The generated chains are random walks with overlapping beads. The system heats up
  strongly for the first few thousand steps, while chains can cross. Discard this part.
- **Uncrossability.** Estimate $r_\mathrm{min}$ from the onset of the radial distribution
  function ([`count_atoms_in_skin_distance()`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.count_atoms_in_skin_distance)), and
  $\ell_\mathrm{max}$ from the upper end of the distribution of
  [`get_bond_lengths()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.get_bond_lengths). Both have small tails, so that the
  single smallest and largest values are not meaningful.

See [Uncrossable DPD Chains: Reproducing Nikunen et al. (2007)](auto_examples/dpd_simulations/plot_dpd_nikunen_bond_rest_length.html.md) for
the bond-length statistics with and without the rest length.

## Langeloth et al. (2013): slip-springs in a melt

The defaults follow Langeloth *et al.* [[LMBohmMullerPlathe13](acknowledgements.html.md#id11)], except for the relocation acceptance and
for the forces of redundant slip-springs. Both can be configured:

| Ingredient                                                                                                                                                                               | Configuration                                                                                                                                                                                                                                                                 |
|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| $a = 25$, $\sigma = 3$, $k = 2$, $\Delta t = 0.06$, $\rho = 3$                                                                                                                           | defaults                                                                                                                                                                                                                                                                      |
| slip-springs created between beads at $r_c/2 < r \le 2 r_c$                                                                                                                              | `config_slipspring_low_cutoff(0.5)`, `config_slipspring_high_cutoff(2.0)` (defaults);<br/>`create_slip_springs(300)` for 3000 beads, i.e., one slip-spring end per 5 beads<br/>($N_e \approx 5$), for all chain lengths (5 to 150)                                            |
| shift move: both ends hop to a random neighbour along the chain, Metropolis test                                                                                                         | `config_shift_one_at_a_time(False)`, `config_shift_possibility_empty(True)` (defaults)                                                                                                                                                                                        |
| a slip-spring collapsing onto one bead is re-created at random                                                                                                                           | `config_slip_spring_collapse_handling(SlipSpringCollapseHandling.RELOCATE_RANDOMLY)` (default)                                                                                                                                                                                |
| relocation of each slip-spring with an end on a chain end: a new pair of a random chain<br/>end and a random bead within the creation distance; neither old end is kept; Metropolis test | automatic in each MC sequence;<br/>`config_slip_spring_relocation_acceptance(SlipSpringRelocationAcceptance.METROPOLIS)`<br/>for the acceptance rule of the paper (*not* the default), see<br/>[Acceptance of slip-spring moves](#dpd-slip-spring-acceptance) |
| slip-springs act like bonds, whatever else connects their beads                                                                                                                          | `config_slip_spring_redundancy_handling(SlipSpringRedundancyHandling.FULL_FORCE)`<br/>(*not* the default)                                                                                                                                                                     |
| 500 DPD steps, then one relocation sweep and 500 shift sweeps                                                                                                                            | `config_num_steps_dpd(500)`, `config_num_steps_mc(500)` (defaults), `run_simulation(n, with_MC=True)`                                                                                                                                                                         |

The paper starts with a shift sequence without relocation, followed by DPD steps:

```python
sim = DPDSimulator(universe, crosslinker_type=99, seed="1")  # no crosslinkers
sim.config_slip_spring_relocation_acceptance(SlipSpringRelocationAcceptance.METROPOLIS)
sim.config_slip_spring_redundancy_handling(SlipSpringRedundancyHandling.FULL_FORCE)
sim.create_slip_springs(300)
for _ in range(500):
    sim.shift_slip_springs()
sim.run_simulation(500)
sim.run_simulation(n_steps, with_MC=True)
```

- By default (`SlipSpringRedundancyHandling.NO_FORCE`), a slip-spring that connects two beads
  that are already bonded, or already connected by another slip-spring, exerts no force. This rule
  is from Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](acknowledgements.html.md#id10)]. The Monte Carlo moves still use its energy, i.e., beads
  and slip-springs sample slightly different ensembles. About 3 to 4 % of the slip-springs are
  redundant at $k = 2$, $\rho = 3$.
- For the control without relocation (their Fig. 11), alternate `run_simulation(500)` and 500 calls
  of `shift_slip_springs()`.
- The dynamic quantities of the paper are given per DPD step, not per unit of time.

## Masubuchi et al. (2016): slip-springs in solution

Masubuchi *et al.* [[MLBohm+16](acknowledgements.html.md#id28)] extend the method to polymer solutions with
explicit single-bead solvent, which interacts like the polymer beads. The DPD part matches the
defaults. The slip-springs have the stiffness of the bonds ($k = 2$). Their number fluctuates
in a grand-canonical ensemble with the fugacity $z = e^{\nu / k_B T}$, with the kinetics of
Uneyama and Masubuchi [[UM12](acknowledgements.html.md#id30)]. Per time step, with $p_0 = k_B T \Delta t / (\zeta_s r_c^2) = 0.06$:

| Ingredient                                                                                                                                          | Configuration                                                                                                               |
|-----------------------------------------------------------------------------------------------------------------------------------------------------|-----------------------------------------------------------------------------------------------------------------------------|
| each end hops to each neighbour with the probability<br/>$p_0 (1 - \tanh(\Delta U / 2 k_B T))$ (Glauber, their Eq. 1); both ends may be on one bead | `config_slip_spring_ensemble(SlipSpringEnsemble.GRAND_CANONICAL)`,<br/>`config_slip_spring_hop_probability(0.06)` (default) |
| slip-springs are destroyed with the probability $p_0$ for each of their ends that is on a<br/>chain end (their Eq. 3)                               | as above                                                                                                                    |
| slip-springs are created between a chain end and a bead within $r_{cs} = 3$, with<br/>the probability $\exp(-U / k_B T)$ (their Eqs. 4 and 5)       | `config_slipspring_high_cutoff(3.0)`, `config_slip_spring_fugacity(z)`                                                      |
| one step of the kinetics per DPD step                                                                                                               | `config_num_steps_dpd(1)`, `config_num_steps_mc(1)`                                                                         |
```python
sim = DPDSimulator(universe, crosslinker_type=99, seed="1")  # no crosslinkers
sim.config_slip_spring_redundancy_handling(SlipSpringRedundancyHandling.FULL_FORCE)
sim.config_slipspring_high_cutoff(3.0)
# optional: start close to the expected number
sim.create_slip_springs(int(0.32 * universe.get_volume() * polymer_volume_fraction**2))
sim.config_slip_spring_ensemble(SlipSpringEnsemble.GRAND_CANONICAL)
sim.config_slip_spring_fugacity(0.0064)
sim.config_num_steps_dpd(1)
sim.config_num_steps_mc(1)
sim.run_simulation(n_steps, with_MC=True)
```

**Choose the fugacity by the density of slip-springs.** The paper states
$e^{\nu / k_B T} = 0.23$ for 0.32 slip-springs per $r_c^3$ in the melt. These two numbers
do not agree with its equations: at fixed bead positions, the equilibrium number of slip-springs is
Poisson distributed with the mean

$$
\langle Z \rangle = z \left(N_a + 2 \sum_{i < j} e^{-k r_{ij}^2 / 2 k_B T}\right),
$$

where the sum runs over all pairs of the $N_a$ beads that admit slip-springs. For
$k = 2$, $\rho = 3$ and chains of 120 beads, 0.32 slip-springs per
$r_c^3$ require $z \approx 0.0064$, whereas 0.23 gives more than 10 per
$r_c^3$. We do not know which definition the authors used. The mean density is
proportional to $z$, so that one run suffices to adjust it. Keep $z$ constant when
the polymer volume fraction is changed: the resulting number of slip-springs is what the paper
predicts.

Further remarks:

- The paper uses 58 chains of 120 beads in a box of $12^3$ for the melt, i.e., a density
  of 4, but states $\rho = 3$. Its slip-springs per chain (18.5, counting both ends) also match a
  density of 4 only.
- The numbers of slip-springs per $r_c^3$ are about 0.31, 0.13, 0.074, 0.040 and 0.015 for
  polymer volume fractions of 1, 0.6, 0.45, 0.3 and 0.15 (read off their Fig. 5).
- Instead of a fixed number of trials within the average bead density (their Eq. 5), the
  simulator draws the created slip-springs from the actual neighbours of each chain end. The
  rates agree on average, and detailed balance also holds if the density fluctuates.
- Slip-springs longer than the capture radius are not destroyed until they are shorter, as they
  could not be created either. The paper does not mention them.
- The number of slip-springs relaxes as slowly as the chains disentangle, since they are only
  created and destroyed at the chain ends.
- As the slip-springs change in every step, the Metal backend cannot batch any steps.

## Schneider et al. (2021): slip-springs in elastomers

Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](acknowledgements.html.md#id10)] crosslink an equilibrated slip-spring melt
(415 chains of $N = 100$ in a $24^3$ box, $\phi_{SS} = 0.1$) and
stretch the resulting networks uniaxially.

| Ingredient                                                                                                                       | Configuration                                                                                                                                                                 |
|----------------------------------------------------------------------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| melt with $\phi_{SS} = 0.1$ slip-springs per bead                                                                                | `create_slip_springs(int(0.1 * n_beads))`, 500/500 MC cadence as above                                                                                                        |
| a shift move that would put both ends on one bead is discarded                                                                   | `config_slip_spring_collapse_handling(SlipSpringCollapseHandling.REJECT)`                                                                                                     |
| Metropolis test for relocations                                                                                                  | `config_slip_spring_relocation_acceptance(SlipSpringRelocationAcceptance.METROPOLIS)`                                                                                         |
| slip-springs between bonded beads exert no force                                                                                 | `config_slip_spring_redundancy_handling(SlipSpringRedundancyHandling.NO_FORCE)` (default)                                                                                     |
| step 1: link each chain end to a random bead of another chain within 1.1                                                         | `config_bond_formation` from the type of the chain ends to the type of the other beads,<br/>with `allow_intramolecular=False`                                                 |
| step 2: link random bead pairs of different chains within 1.1, up to $\phi_{cl}$<br/>crosslinks per bead (0.02 to 0.15) in total | `config_bond_formation` among the other beads, with `allow_intramolecular=False`                                                                                              |
| slip-springs never move to a crosslinked bead, and are trapped on their chains                                                   | `config_slip_spring_crosslink_handling(SlipSpringCrosslinkHandling.EXCLUDE_CROSSLINKED_BEADS)`<br/>(*not* the default), `config_allow_relocation_in_network(False)` (default) |
| single-step affine uniaxial stretch at constant volume, $\lambda = 1.1 \dots 1.8$                                                | `deform_box_immediately(Box(L / lam**0.5, L / lam**0.5, L * lam))`                                                                                                            |
| normal tension $\sigma_N = \sigma_{zz} - (\sigma_{xx} + \sigma_{yy})/2$ (their Eq. 10)                                           | `-(P_zz - (P_xx + P_yy) / 2)` from `STRESS_XX`, `STRESS_YY`, `STRESS_ZZ`                                                                                                      |
```python
BEAD, END = 1, 3
for atom in universe.get_atoms_by_degree(1):
    universe.replace_atom_type(atom.get_id(), END)

# no bead has the crosslinker type: beads of this type do not carry slip-springs
sim = DPDSimulator(universe, crosslinker_type=99, seed="1")
sim.config_slip_spring_collapse_handling(SlipSpringCollapseHandling.REJECT)
sim.config_slip_spring_relocation_acceptance(SlipSpringRelocationAcceptance.METROPOLIS)
sim.config_slip_spring_crosslink_handling(
    SlipSpringCrosslinkHandling.EXCLUDE_CROSSLINKED_BEADS
)
sim.create_slip_springs(int(0.1 * n_beads))
sim.run_simulation(5_000_000, with_MC=True)

n_ends = 2 * n_chains
n_rest = round(phi_cl * n_beads) - n_ends
for n_links, from_type in ((n_ends, END), (n_rest, BEAD)):
    sim.config_bond_formation(
        n_links, {BEAD: 3, END: 2}, 1.1, 1, from_type, BEAD, allow_intramolecular=False
    )
    while sim.get_nr_of_bonds_to_form() > 0:
        sim.run_simulation(1)
sim.run_simulation(5_000_000, with_MC=True)

sim.deform_box_immediately(Box(L / lam**0.5, L / lam**0.5, L * lam))
sim.run_simulation(5_000_000, with_MC=True)
# then average the stress for another 1_000_000 steps, with_MC=True
```

- $\sigma_N$ is a difference of true (Cauchy) stresses, not a nominal stress. The modulus follows
  from $\sigma_N = G (\lambda^2 - 1/\lambda)$, and the Mooney–Rivlin plot shows
  $\sigma_N / (\lambda^2 - 1/\lambda) = 2 C_1 + 2 C_2 / \lambda$.
- The equilibration times are those of the paper. It measures the linear viscoelasticity during
  another $10^7$ steps, and averages everything over 10 independent networks.
- Molecules for `allow_intramolecular=False` are the connected components of the
  bonds when the simulator is constructed, i.e., the original chains, so step 2 still
  forbids links within one chain after step 1 has joined chains together. Likewise,
  `EXCLUDE_CROSSLINKED_BEADS` refers to the bonds formed since then. Therefore, use the same
  simulator (or its restart file) throughout: constructing a new one from
  [`get_universe()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.get_universe) loses both.
- The paper does not state what happens to a slip-spring on a bead that is being crosslinked. In the
  simulator, it can leave along the original chain, but not return. It stays if both neighbours
  are crosslinked, too.
- With `config_allow_relocation_in_network(True)`, slip-springs next to a crosslink relocate as if
  they were at a chain end. The networks for which the paper lets slip-springs move
  as in a melt, passing the crosslinks, are not available.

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
$k = 2$, about 8 % of all slip-springs of a melt at $\rho = 3$ are shorter than 0.5
(2 %) or longer than 2 (6 %) at equilibrium. Select `SlipSpringRelocationAcceptance.METROPOLIS` to follow the papers
literally.

Three features violate detailed balance by construction, whatever the acceptance rule:

- `SlipSpringCollapseHandling.RELOCATE_RANDOMLY` (default, as published by
  Langeloth *et al.* [[LMBohmMullerPlathe13](acknowledgements.html.md#id11)]) re-creates a slip-spring elsewhere. Use `REJECT`
  for strict detailed balance.
- During crosslinking, a bead may gain a third bond while it carries a slip-spring. The
  slip-spring can leave this bead, but not return: along any of its bonds, including the
  crosslink, or along the original chain only, with
  `SlipSpringCrosslinkHandling.EXCLUDE_CROSSLINKED_BEADS`. Slip-springs on
  beads of the crosslinker type are also relocated; those on other branched beads are only
  shifted.
- With `SlipSpringRedundancyHandling.NO_FORCE` (default), the energy of redundant slip-springs
  enters the Monte Carlo moves, but not the forces on the beads. Use `FULL_FORCE` for a consistent
  energy.

The grand-canonical ensemble does not use these moves. It samples
$\pi \propto \frac{z^Z}{Z!} \exp(-U / k_B T)$ over the number $Z$ of slip-springs and all
ordered pairs of admissible beads, including pairs of a bead with itself. The hops obey detailed
balance, as $p_0 (1 - \tanh(\Delta U / 2 k_B T))$ is proportional to
$1 / (1 + e^{\Delta U / k_B T})$. For a pair of a chain end and another bead within the
capture radius, creation at the rate $2 p_0 z e^{-U / k_B T}$ balances destruction at the rate
$p_0$. The factor 2 is due to the two orders of the pair.

## Observables

- Temperature, pressure, stress tensor components, and slip-spring statistics:
  [`OutputConfiguration`](api/pylimer_tools_cpp.OutputConfiguration.html.md#pylimer_tools_cpp.OutputConfiguration) with
  [`config_step_output()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_step_output) or
  [`config_average_output()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_average_output).
- Shear stress relaxation modulus $G(t)$ via Green–Kubo:
  [`config_auto_correlator_output()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_auto_correlator_output) on the
  off-diagonal stress components (multi-tau correlator, Ramírez *et al.* [[RamirezSVL10](acknowledgements.html.md#id4)]).
  The output is the plain correlation of the stress, i.e.,
  $G(t) = \frac{V}{3 k_B T} \sum_{\alpha\beta \in \{xy, xz, yz\}}
  \langle \sigma_{\alpha\beta}(t) \sigma_{\alpha\beta}(0) \rangle$. Sample every step
  (`use_every = 1`), as in [Multi-Scale Rheology: DPD Slip-Spring Melt vs. Crosslinked Network](auto_examples/dpd_simulations/plot_dpd_slipspring_rheology.html.md).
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
- The Metal backend only supports the integrator of Groot and Warren [[GW97](acknowledgements.html.md#id26)] and uniformly
  distributed random numbers.
- The relocation and shift sweeps of the canonical ensemble always run together; call
  [`shift_slip_springs()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.shift_slip_springs) to shift only.
