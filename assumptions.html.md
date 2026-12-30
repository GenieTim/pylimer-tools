# Assumptions

Quite a few assumptions were made in the making of this library,
some of which have been addressed and overcome, others still remaining.
They are all found in the documentation of the respective functions.

Here, we repeat them. If your system complies with these assumptions,
you have no reason to be worried.
On the other hand, if you encounter problems or get unexpected results,
you may want to check whether your system violates one of these assumptions.

1. Network strands and their atoms are at maximum bifunctional
2. There is only ever one atom type that is a crosslink
3. Entanglements do not bond molecules: in MEHP computations, a molecule that is only entangled with the network
   (and not chemically bonded to it) counts towards the soluble fraction, unless it is under tension itself
   (e.g. a ring held by two entanglements)

## Periodic Boundary Conditions

This is a heads-up regarding the handling of periodic boundary conditions (PBC).
In most of the simulators and MEHP implementations of pylimer-tools, there are two implementations of the PBC.

When working with molecular dynamics simulations, especially those involving polymer networks, it is crucial to ensure that the simulation box is large enough to accommodate the periodic boundary conditions.
If the box is too small, it can lead to artifacts in the simulation results, such as unphysical interactions between atoms that are supposed to be separated by the periodic boundaries, or bonds that are shorter than they should be and flip directions due to the minimum image convention.

Particularly the latter can happen in the Force Balance, Maximum Entropy Homogenization Procedure (MEHP), where springs represent entire polymer chains.
In those cases, it is the periodic boundary conditions that prevent chains from collapsing.
If the conventional implementations of PBC are used (such as the one provided in LAMMPS), an exemplaric chain that spans the whole box would collapse, rather than staying elastically effective.
To avoid these issues, pylimer-tools defaults to *not* assuming that the simulation box is large enough for minimum-image PBC (assume_box_large_enough = False). Instead, it tracks periodic box offsets per bond or strand so that bonds or chains longer than half the box length are handled without collapsing or flipping direction.

When initializing your simulation, leave assume_box_large_enough at its default (False) if you are not confident that all bonds will remain shorter than half the box length.
Note, however, that this default mode still assumes that the initial configuration of the structure has bonds that are all shorter than half the box length, since those are used to determine the initial offsets imposed by the PBC.

Only enable the large-box assumption if you are confident that your simulation box is sufficiently large for minimum-image PBC:

- Both [`DPDSimulator`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator) and [`MEHPSimulator`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) accept an `assume_box_large_enough` keyword argument (default `False`) in their constructors.
- [`pylimer_tools_cpp.DPDSimulator.config_assume_box_large_enough()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.config_assume_box_large_enough) (also aliased as [`assume_box_large_enough()`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator.assume_box_large_enough)) and [`pylimer_tools_cpp.MEHPSimulator.config_assume_box_large_enough()`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator.config_assume_box_large_enough) accept a boolean flag (default `True` when called explicitly; pass `False` to re-enable tracked periodic box offsets).

#### NOTE
**Triclinic and Generally Deformed Boxes**: [`Box`](api/pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box) supports orthorhombic, LAMMPS upper-triangular triclinic (`xy`, `xz`, `yz`), and arbitrary right-handed $3\times 3$ cell matrices $H = [\mathbf{a}, \mathbf{b}, \mathbf{c}]$ (via [`deformed_by()`](api/pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box.deformed_by), [`with_simple_shear()`](api/pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box.with_simple_shear), and [`from_cell_matrix()`](api/pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box.from_cell_matrix)). Minimum-image PBC ([`apply_pbc()`](api/pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box.apply_pbc) / [`get_offset()`](api/pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box.get_offset)) uses 3D LLL/Minkowski lattice reduction and exact Voronoi cell refinement, remaining exact even for large shear strains ($|\gamma| > 0.5$). Keep in mind that LAMMPS data-file export ([`DataFileWriter`](api/pylimer_tools_cpp.DataFileWriter.html.md#pylimer_tools_cpp.DataFileWriter)) requires an upper-triangular LAMMPS triclinic cell matrix.

#### NOTE
Purely topological utilities such as [`pylimer_tools_cpp.Universe.peel_topological_leaves()`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.peel_topological_leaves),
[`pylimer_tools_cpp.Universe.identify_active_atoms()`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe.identify_active_atoms), and
[`pylimer_tools_cpp.peel_topological_leaves()`](api/pylimer_tools_cpp.peel_topological_leaves.html.md#pylimer_tools_cpp.peel_topological_leaves) do not use coordinates or PBC at all:
they retain all 2-core cycles (including local non-PBC loops, which can still become
elastically active when an entanglement or slip-link is associated with them) and prune all
crosslinker-less rings (even PBC-spanning ones). See
[Leaf Pruning & PBC](auto_examples/structure_analysis/plot_topological_leaf_pruning_vs_pbc.html.md) for an
example comparing topological leaf pruning with PBC-aware MEHP force balance.

## Network Generation with MCUniverseGenerator

**Beads between cross-linkers**: the strands are ideal (phantom) chains, so beads can overlap.
[`config_chain_equilibration_mode()`](api/pylimer_tools_cpp.MCUniverseGenerator.html.md#pylimer_tools_cpp.MCUniverseGenerator.config_chain_equilibration_mode) selects how the
beads are sampled. By default (`METROPOLIS_MC` with 0 steps), the size of the strands is right,
but the bond lengths are not distributed as in a Gaussian chain. `EXACT_GAUSSIAN` samples
Gaussian chains directly, but uses $\langle b^2 \rangle$ only, so it does not suit bonds of
(nearly) fixed length. See [Bead Sampling](auto_examples/network_generator/plot_chain_equilibration_modes.html.md) for a comparison.

**Minimum-image box size during linking**:
During strand linking, partner distances are evaluated using the minimum-image convention on the
simulation box. If the box’s minimum perpendicular thickness $L_{\min}$ is small relative to
the ideal RMS strand end-to-end size
$R_{\mathrm{rms}} = \sqrt{C_{\infty} N_{\mathrm{bonds}} \langle b^2 \rangle}$
(specifically $L_{\min} < 3 R_{\mathrm{rms}}$), minimum-image linking will compress strand
conformations and emit a warning to stderr. Choose a box with minimum perpendicular thickness at
least $3 R_{\mathrm{rms}}$ to avoid finite-size compression.

**Linking to a soluble fraction**:
[`link_strands_to_soluble_fraction()`](api/pylimer_tools_cpp.MCUniverseGenerator.html.md#pylimer_tools_cpp.MCUniverseGenerator.link_strands_to_soluble_fraction) narrows down the
number of links with a fast estimate from the connectivity and the periodic offsets. The decision
to stop is always based on a force relaxation of the phantom network, i.e., without
entanglements. The soluble fraction changes in steps, by whole strands or clusters, so the
result is at or below the target rather than exactly on it, in particular in small systems. It stays
above the target only if there are no more strand ends to link.

## RouseBrownianSimulator (Free-Space Dynamics)

Unlike [`DPDSimulator`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator) and [`MEHPSimulator`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator),
[`RouseBrownianSimulator`](api/pylimer_tools_cpp.RouseBrownianSimulator.html.md#pylimer_tools_cpp.RouseBrownianSimulator) evolves bead coordinates in unbounded
3D free space ($\mathbb{R}^3$) with **no periodic boundary conditions**:

- **No PBC wrapping**: Spring forces, end-to-end vectors, radii of gyration, and bead
  displacements are evaluated directly in Cartesian free space without minimum-image wrapping
  or tracked periodic box offsets.
- **Universe initialization**: When constructing from a [`Universe`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)
  (via constructor or `from_universe`), the coordinates are unwrapped once, according to
  [`RouseUnwrapMode`](api/pylimer_tools_cpp.RouseUnwrapMode.html.md#pylimer_tools_cpp.RouseUnwrapMode):
  - `IMAGE_FLAGS` trusts the periodic image flags (`nx`, `ny`, `nz`). Bonds can then be
    longer than half the box length, but the flags have to be right for every bond. They are not
    for bonds formed between different periodic images, e.g. during the curing with
    [`DPDSimulator`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator): choose `BOND_CONTOUR` for these.
  - `BOND_CONTOUR` ignores the flags and walks along the bonds of each molecule, starting from
    its first atom. This assumes that all bonds are shorter than half the box length.
  - `AUTO` (the default) uses the image flags if any of them is non-zero in the whole universe.
    If all are zero, they are considered missing, and the bonds are followed. Pass
    `IMAGE_FLAGS` if the flags are zero on purpose and there are bonds longer than half the box.
- **Structures connected to their own periodic images**:
  [`RouseBrownianSimulator`](api/pylimer_tools_cpp.RouseBrownianSimulator.html.md#pylimer_tools_cpp.RouseBrownianSimulator) does not support percolating networks and
  box-spanning loops, since it does not track periodic box offsets. Some of their bonds (with
  `BOND_CONTOUR`, one per independent box-spanning cycle) start out stretched by about the box
  length, and contract, as nothing holds the structure at the size of the box. Use
  [`DPDSimulator`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator) or [`MEHPSimulator`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) for
  these: both track the offsets by default (`assume_box_large_enough = False`).
- **0-based vertex indexing**: Edge lists, node queries (such as `end_to_end_node_a` /
  `end_to_end_node_b`), and `Universe` bond extraction use contiguous 0-based graph
  vertex indices $[0, N - 1]$ (not 1-based LAMMPS atom IDs).
- **Self-loops**: Self-loops ($u = v$) contribute zero spring force and are omitted from
  the assembled graph Laplacian $L$ (though any supplied edge weights are still validated
  to be finite and strictly positive).
- **Units & finite-timestep damping**: The simulator defaults to reduced units with
  $k_B = 1.0$, edge weights $w_e$ scaling spring stiffnesses as
  $k_{\mathrm{eff},e} = k w_e$, and Backward Euler time-stepping damping each normal
  mode’s stationary variance by $(1 + \Delta t k \lambda_p / (2\gamma))^{-1}$
  (exact equipartition is recovered as $\Delta t \to 0$).

## Normal Mode Analysis: Units and Missing Contributions

[`NormalModeAnalyzer`](api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer) uses the connectivity (Laplacian)
matrix of the bond graph only: coordinates, box and periodic offsets are ignored.
The matrix entries are spring constants in units of a reference spring constant
$K$ (for Gaussian strands, $K = 3 k_B T / b^2$), and every node has
the same friction coefficient $\zeta$. With the eigenvalues
$\lambda_i > 0$ of this matrix, time and angular frequency are measured in
units of $\tau_0 = \zeta / K$ and $1 / \tau_0$, and the reduced Rouse
sums are

$$
G(t) = \sum_i w_i e^{-2 \lambda_i t}, \quad
G'(\omega) = \sum_i w_i \frac{x_i^2}{1 + x_i^2}, \quad
G''(\omega) = \sum_i w_i \frac{x_i}{1 + x_i^2}, \quad
x_i = \frac{\omega}{2 \lambda_i},
$$

where $w_i$ is the number of modes represented by $\lambda_i$.
A modulus in physical units is $k_B T / V$ times these sums.

The sums describe the relaxation of fluctuations only. For a percolated network
they vanish for $\omega \to 0$: the equilibrium modulus $G_{eq}$ is
not part of them and has to be added,

$$
G'_{total}(\omega) = G_{eq} + \frac{k_B T}{V} G'(\omega \tau_0),
$$

with $G_{eq}$ for instance from [`MEHPSimulator`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator).
For pinned or tethered nodes (matrices with non-zero row sums, see
[`from_matrix()`](api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer.from_matrix)), the respective
components have no zero mode.
