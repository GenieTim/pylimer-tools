"""
Soluble weight fraction of small hand-built systems with a known answer.

A molecule is soluble if it is not chemically bonded to the active network and
does not carry tension itself. Being entangled alone does not change this,
irrespective of the entanglement representation and of whether the network is
assumed to be complete.
"""

import unittest
from typing import Callable, List, Optional, Tuple

from pylimer_tools_cpp import (
    AtomPairEntanglements,
    EntanglementMode,
    LinearSystemMEHPSolver,
    LinkSwappingMode,
    MEHPLinearSolverConfig,
    MEHPNetwork,
    MEHPSimulator,
    MEHPSlipLinkSolverConfig,
    SlipMode,
    StructureSimplificationMode,
    Universe,
)

BOX_LENGTH = 10.0
Position = Tuple[float, float, float]

# three self-loops on one crosslinker, each spanning the box: 1 + 3 * 9 atoms
NR_OF_NETWORK_ATOMS = 28
FREE_CHAIN: List[Position] = [(5, i - 2, 0) for i in range(7)]
# does not span the box
FREE_RING: List[Position] = [
    (5, 1, 0),
    (5, 2, 0),
    (5, 3, 0),
    (5, 3, 1),
    (5, 2, 1),
    (5, 1, 1),
]


class SystemBuilder:
    """
    Assemble a Universe from crosslinkers and the strands between them.
    Atom IDs are handed out consecutively, starting at 1.
    """

    def __init__(self) -> None:
        self.positions: List[Position] = []
        self.types: List[int] = []
        self.bonds: List[Tuple[int, int]] = []

    def add_atom(self, position: Position, atom_type: int = 1) -> int:
        self.positions.append(position)
        self.types.append(atom_type)
        return len(self.positions)

    def add_strand(
        self,
        points: List[Position],
        start: Optional[int] = None,
        end: Optional[int] = None,
    ) -> List[int]:
        ids = [self.add_atom(point) for point in points]
        self.bonds.extend(zip(ids[:-1], ids[1:]))
        if start is not None:
            self.bonds.append((start, ids[0]))
        if end is not None:
            self.bonds.append((ids[-1], end))
        return ids

    def build(self) -> Universe:
        universe = Universe(BOX_LENGTH, BOX_LENGTH, BOX_LENGTH)
        images = [[int(p[d] // BOX_LENGTH) for p in self.positions] for d in range(3)]
        wrapped = [[p[d] % BOX_LENGTH for p in self.positions] for d in range(3)]
        universe.add_atoms(
            list(range(1, len(self.positions) + 1)), self.types, *wrapped, *images
        )
        universe.add_bonds([a for a, _ in self.bonds], [b for _, b in self.bonds])
        return universe


def along(axis: int, coordinates: List[float]) -> List[Position]:
    return [tuple(c if d == axis else 0 for d in range(3)) for c in coordinates]


def build_universe(
    free_molecule: List[Position], is_ring: bool = False
) -> Tuple[Universe, List[List[int]]]:
    """
    Build the network plus one molecule not bonded to it.

    :return: The universe and the atom IDs of the three loops and the molecule
    """
    builder = SystemBuilder()
    crosslink = builder.add_atom((0, 0, 0), 2)
    molecules = [
        builder.add_strand(along(axis, range(1, 10)), crosslink, crosslink)
        for axis in range(3)
    ]
    molecules.append(builder.add_strand(free_molecule))
    if is_ring:
        builder.bonds.append((molecules[-1][-1], molecules[-1][0]))
    return builder.build(), molecules


def build_network(
    universe: Universe,
    entangled_atoms: List[Tuple[int, int]],
    mode: EntanglementMode,
) -> MEHPNetwork:
    entanglements = AtomPairEntanglements()
    entanglements.pairs_of_atoms = entangled_atoms
    return MEHPNetwork.from_universe(universe, entanglements, entanglement_mode=mode)


class TestSolubleWeightFraction(unittest.TestCase):
    def check_fractions(
        self,
        network: MEHPNetwork,
        nr_of_soluble_atoms: int,
        nr_of_active_atoms: int = NR_OF_NETWORK_ATOMS,
        config: Optional[MEHPSlipLinkSolverConfig] = None,
        add_slip_link: Optional[Callable[[MEHPSimulator], None]] = None,
    ) -> None:
        nr_of_atoms = nr_of_active_atoms + nr_of_soluble_atoms
        for assume_complete in (False, True):
            with self.subTest(assume_complete=assume_complete):
                sim = MEHPSimulator(network)
                sim.config_assume_network_is_complete(assume_complete)
                if add_slip_link is not None:
                    add_slip_link(sim)
                if config is None:
                    sim.run()
                else:
                    sim.run(config)
                self.assertAlmostEqual(
                    sim.get_soluble_weight_fraction(),
                    nr_of_soluble_atoms / nr_of_atoms,
                )
                self.assertAlmostEqual(
                    sim.get_active_weight_fraction(),
                    nr_of_active_atoms / nr_of_atoms,
                )
                self.assertAlmostEqual(sim.get_dangling_weight_fraction(), 0.0)
                self.assertAlmostEqual(
                    sim.count_active_clustered_atoms(), nr_of_active_atoms
                )

    def test_entanglements_do_not_make_molecules_insoluble(self) -> None:
        for molecule, is_ring in ((FREE_CHAIN, False), (FREE_RING, True)):
            universe, (loop_x, loop_y, _, free) = build_universe(molecule, is_ring)
            one_entanglement = [(loop_x[4], free[3])]
            two_entanglements = [(loop_x[4], free[1]), (loop_y[4], free[4])]
            for mode, entangled_atoms in (
                (EntanglementMode.NONE, []),
                (EntanglementMode.MERGED_LINKS, one_entanglement),
                (EntanglementMode.MERGED_LINKS, two_entanglements),
                (EntanglementMode.SPRING, one_entanglement),
                (EntanglementMode.SPRING, two_entanglements),
            ):
                with self.subTest(is_ring=is_ring, mode=mode, n=len(entangled_atoms)):
                    network = build_network(universe, entangled_atoms, mode)
                    # a ring cannot slide out: held by two entanglements, it is
                    # under tension and therefore part of the network
                    if is_ring and len(entangled_atoms) == 2:
                        self.check_fractions(
                            network, 0, NR_OF_NETWORK_ATOMS + len(molecule)
                        )
                    else:
                        self.check_fractions(network, len(molecule))

    def test_slip_links_do_not_make_molecules_insoluble(self) -> None:
        universe, _ = build_universe(FREE_CHAIN)
        network = build_network(universe, [], EntanglementMode.MERGED_LINKS)
        contour_lengths = list(network.strand_contour_length)
        free_strand = contour_lengths.index(len(FREE_CHAIN) - 1)
        network_strand = contour_lengths.index(max(contour_lengths))

        def add_slip_link(sim: MEHPSimulator) -> None:
            sim.add_slip_links([network_strand], [free_strand], [5.0], [0.0], [0.0])

        sliding = MEHPSlipLinkSolverConfig()
        sliding.slip_mode = SlipMode.SLIDING
        sliding.link_swapping_mode = LinkSwappingMode.NO_SWAPPING
        for name, config in (("fixed", None), ("sliding", sliding)):
            with self.subTest(slip=name):
                self.check_fractions(
                    network,
                    len(FREE_CHAIN),
                    config=config,
                    add_slip_link=add_slip_link,
                )


class TestSolubleWeightFractionAfterTopologyChanges(unittest.TestCase):
    def check_fractions(
        self,
        sim: MEHPSimulator,
        nr_of_soluble_atoms: int,
        nr_of_active_atoms: int,
        nr_of_atoms: int,
    ) -> None:
        nr_of_dangling_atoms = nr_of_atoms - nr_of_soluble_atoms - nr_of_active_atoms
        self.assertAlmostEqual(
            sim.get_soluble_weight_fraction(), nr_of_soluble_atoms / nr_of_atoms
        )
        self.assertAlmostEqual(
            sim.get_active_weight_fraction(), nr_of_active_atoms / nr_of_atoms
        )
        self.assertAlmostEqual(
            sim.get_dangling_weight_fraction(), nr_of_dangling_atoms / nr_of_atoms
        )

    def test_removed_primary_loops_stay_part_of_the_system(self) -> None:
        builder = SystemBuilder()
        first = builder.add_atom((0, 0, 0), 2)
        second = builder.add_atom((5, 0, 0), 2)
        builder.add_strand(along(0, [1, 2, 3, 4]), first, second)
        builder.add_strand(along(0, [6, 7, 8, 9]), second, first)
        # primary loops: one spanning the box, one local
        builder.add_strand(along(1, range(1, 10)), first, first)
        builder.add_strand(
            [(1, 1, 1), (2, 1, 1), (2, 2, 1), (1, 2, 1), (1, 1, 2)], second, second
        )
        builder.add_strand([(5, 5, i) for i in range(7)])  # free chain
        universe = builder.build()

        for assume_complete in (False, True):
            with self.subTest(assume_complete=assume_complete):
                sim = MEHPSimulator(
                    MEHPNetwork.from_universe(
                        universe,
                        entanglement_mode=EntanglementMode.NONE,
                        remove_primary_loops=True,
                    )
                )
                sim.config_assume_network_is_complete(assume_complete)
                sim.run()
                self.check_fractions(sim, 7, 10, 31)
                # merging the remaining strands must not lose the loops' atoms
                sim.unlink_bifunctional_links()
                self.check_fractions(sim, 7, 10, 31)

    def break_strands(
        self, sim: MEHPSimulator, method: str, breaking_length: float
    ) -> None:
        sim.run()
        if method == "manual":
            self.assertEqual(sim.break_too_long_strands(breaking_length), self.broken)
        elif method == "linear solver":
            config = MEHPLinearSolverConfig()
            config.spring_breaking_length = breaking_length
            config.simplification_mode = StructureSimplificationMode.NO_SIMPLIFICATION
            sim.run(LinearSystemMEHPSolver(config))
        else:
            config = MEHPSlipLinkSolverConfig()
            config.spring_breaking_length = breaking_length
            config.simplification_mode = StructureSimplificationMode.INACTIVE_THEN_X2F
            sim.run(config)
        sim.run()

    def check_breaking(
        self,
        universe: Universe,
        nr_of_soluble_atoms: int,
        nr_of_active_atoms: int,
        nr_of_atoms: int,
    ) -> None:
        for method in ("manual", "linear solver", "slip-link solver"):
            for assume_complete in (False, True):
                # the solver removing inactive strands resets the setting
                if method == "slip-link solver" and assume_complete:
                    continue
                with self.subTest(method=method, assume_complete=assume_complete):
                    sim = MEHPSimulator(
                        MEHPNetwork.from_universe(
                            universe, entanglement_mode=EntanglementMode.NONE
                        )
                    )
                    sim.config_assume_network_is_complete(assume_complete)
                    self.break_strands(sim, method, 1.5)
                    self.check_fractions(
                        sim, nr_of_soluble_atoms, nr_of_active_atoms, nr_of_atoms
                    )

    def test_broken_strand_stays_attached_as_dangling_material(self) -> None:
        builder = SystemBuilder()
        crosslink = builder.add_atom((0, 0, 0), 2)
        # spans the box with 2 length units per bond, the others with 1
        builder.add_strand(along(0, [2, 4, 6, 8]), crosslink, crosslink)
        builder.add_strand(along(1, range(1, 10)), crosslink, crosslink)
        builder.add_strand(along(2, range(1, 10)), crosslink, crosslink)
        builder.add_strand([(5, i - 2, 0) for i in range(7)])  # free chain

        self.broken = 1
        self.check_breaking(builder.build(), 7, 19, 30)

    def test_breaking_can_make_part_of_the_network_soluble(self) -> None:
        builder = SystemBuilder()
        first = builder.add_atom((0, 0, 0), 2)
        builder.add_strand(along(1, range(1, 10)), first, first)
        builder.add_strand(along(2, range(1, 10)), first, first)
        # a second crosslink, held in the network by two taut strands
        second = builder.add_atom((5, 0, 0), 2)
        builder.add_strand(along(0, [1.7, 3.3]), first, second)
        builder.add_strand(along(0, [6.7, 8.3]), second, first)
        builder.add_strand([(5, 1, 0), (5, 2, 0), (5, 3, 0)], second)

        # soluble: the second crosslink, its dangling chain and half of each
        # broken strand
        self.broken = 2
        self.check_breaking(builder.build(), 6, 19, 27)


if __name__ == "__main__":
    unittest.main()
