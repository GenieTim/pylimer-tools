#!/usr/bin/env python

import copy
import os
import sys
import unittest

import numpy as np
import pandas as pd
import pandas.testing as pd_testing

from pylimer_tools_cpp import (
    Atom,
    EntanglementFilteringMode,
    EntanglementMode,
    LoopCycleMode,
    LoopEntanglementResult,
    MEHPSimulator,
    Molecule,
    MoleculeType,
    Universe,
    detect_loop_entanglements,
)

if __name__ == "__main__":
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../.."))
from tests.pylimer_tools.universeUsingTestCase import UniverseUsingTestCase


class TestEntities(UniverseUsingTestCase):
    def assert_series_equal(self, a, b, msg):
        try:
            pd_testing.assert_series_equal(a, b)
        except AssertionError as e:
            raise self.failureException(msg) from e

    def setUp(self):
        self.addTypeEqualityFunc(pd.Series, self.assert_series_equal)
        super().setUp()

    def test_universe(self):
        self.assertIsInstance(self.emptyUniverse, Universe)
        # self.assertIsInstance(universe.getUnderlyingGraph(), igraph.Graph)
        # check that the except paths work too: non-existant atom ids & type
        self.assertEqual([], self.emptyUniverse.get_atoms_by_type(1))
        self.assertRaises(IndexError, lambda: self.emptyUniverse.get_atom(1))

        self.assertCountEqual([], self.emptyUniverse.get_molecules(0))
        self.assertCountEqual([], self.emptyUniverse.get_chains_with_crosslinker(0))
        self.assertEqual(0, self.emptyUniverse.get_nr_of_atoms())

        atom = self.testUniverseSmall.get_atom(1)
        self.assertEqual(
            atom,
            Atom(
                self.testAtomsSmall.iloc[0]["id"],
                self.testAtomsSmall.iloc[0]["type"],
                self.testAtomsSmall.iloc[0]["x"],
                self.testAtomsSmall.iloc[0]["y"],
                self.testAtomsSmall.iloc[0]["z"],
                self.testAtomsSmall.iloc[0]["nx"],
                self.testAtomsSmall.iloc[0]["ny"],
                self.testAtomsSmall.iloc[0]["nz"],
            ),
        )
        self.assertIsInstance(atom, Atom)

    def test_molecule_entity(self):
        universe = self.testUniverseSmall
        self.assertEqual(4, len(universe.get_atoms_by_type(1)))
        self.assertEqual(2, len(universe.get_atoms_by_type(2)))
        molecules = universe.get_molecules(0)
        self.assertEqual(len(molecules), 2)
        self.assertEqual(molecules[0].get_nr_of_atoms(), 3)
        self.assertEqual(
            np.sum([m.get_nr_of_atoms() for m in molecules]), len(self.testAtomsSmall)
        )
        molecules = universe.get_molecules(2)
        self.assertEqual(len(molecules), 2)
        self.assertEqual(len(universe.get_chains_with_crosslinker(0)), 2)
        for molecule in molecules:
            self.assertIsInstance(molecule, Molecule)
        for molecule in universe.get_molecules(0):
            self.assertIsInstance(molecule, Molecule)
        for molecule in universe.get_chains_with_crosslinker(0):
            self.assertIsInstance(molecule, Molecule)
            self.assertEqual(molecule.get_strand_type(), MoleculeType.FREE_CHAIN)

        chains_with_crosslinker = universe.get_chains_with_crosslinker(2)
        self.assertEqual(
            chains_with_crosslinker[0].get_strand_type(), MoleculeType.FREE_CHAIN
        )
        self.assertEqual(
            chains_with_crosslinker[1].get_strand_type(), MoleculeType.DANGLING_CHAIN
        )
        universe_clone = copy.copy(universe)
        self.assertEqual(universe.get_nr_of_atoms(), universe_clone.get_nr_of_atoms())

        # New cluster / molecule count and multi-type omission APIs
        self.assertEqual(self.emptyUniverse.get_nr_of_clusters(), 0)
        self.assertEqual(self.emptyUniverse.get_cluster_sizes(), [])
        self.assertEqual(self.emptyUniverse.get_nr_of_molecules(-1), 0)
        self.assertEqual(self.emptyUniverse.get_molecules([2, 3]), [])

        self.assertEqual(universe.get_nr_of_clusters(), len(universe.get_clusters()))
        self.assertEqual(
            sorted(universe.get_cluster_sizes()),
            sorted([c.get_nr_of_atoms() for c in universe.get_clusters()]),
        )
        self.assertEqual(universe.get_nr_of_molecules(), len(universe.get_molecules()))
        self.assertEqual(
            universe.get_nr_of_molecules(2), len(universe.get_molecules(2))
        )
        self.assertEqual(universe.get_molecules([1, 2]), [])

    def test_molecule_entity_iterations(self):
        molecules = self.testUniverseSmall.get_molecules(0)
        # test iteration & return type
        for molecule in molecules:
            self.assertIsInstance(molecule, Molecule)
        # test calculations
        self.assertEqual(molecules[0].compute_end_to_end_distance(), 2)
        self.assertEqual(np.mean(molecules[0].compute_bond_lengths()), 1.0)

    def test_atom_entity(self):
        atom1 = Atom(1, 1, 0.0, 0.0, 0.0, 0, 0, 0)
        self.assertIsInstance(atom1, Atom)
        self.assertEqual(atom1.get_type(), 1)
        self.assertEqual(atom1.get_id(), 1)
        self.assertEqual(atom1.get_x(), 0)
        self.assertEqual(atom1.get_y(), 0)
        self.assertEqual(atom1.get_z(), 0)
        self.assertEqual(atom1.get_nx(), 0)
        self.assertEqual(atom1.get_ny(), 0)
        self.assertEqual(atom1.get_nz(), 0)

    def test_loop_entanglements_python_bindings(self):
        """Test find_loop_entanglements and detect_loop_entanglements Python APIs."""
        # Hopf-linked primary loops (net Lk = +-1) vs reverse-wrapped poke (net Lk = 0)
        u_hopf = Universe(20.0, 20.0, 20.0)
        hopf_pts = [
            # Loop A (x=1 center? No, around (10,10,10) in z=10)
            (2, 8.0, 10.0, 10.0),
            (1, 10.0, 8.0, 10.0),
            (1, 12.0, 10.0, 10.0),
            (1, 10.0, 12.0, 10.0),
            # Loop B in y=10 linking through Loop A at x=10
            (2, 14.0, 10.0, 10.0),
            (1, 12.0, 10.0, 12.0),
            (1, 10.0, 10.0, 12.0),
            (1, 10.0, 10.0, 8.0),
            (1, 12.0, 10.0, 8.0),
        ]
        u_hopf.add_atoms(
            list(range(1, len(hopf_pts) + 1)),
            [p[0] for p in hopf_pts],
            [p[1] for p in hopf_pts],
            [p[2] for p in hopf_pts],
            [p[3] for p in hopf_pts],
            [0] * len(hopf_pts),
            [0] * len(hopf_pts),
            [0] * len(hopf_pts),
        )
        u_hopf.add_bonds(
            [1, 2, 3, 4, 5, 6, 7, 8, 9],
            [2, 3, 4, 1, 6, 7, 8, 9, 5],
        )

        intersections = u_hopf.find_loop_entanglements([0, 1, 2, 3], [4, 5, 6, 7, 8])
        self.assertEqual(len(intersections), 1)
        self.assertGreater(abs(intersections[0].direction), 0.0)

        res = detect_loop_entanglements(
            u_hopf,
            crosslinker_type=2,
            max_cycle_order=6,
            cycle_mode=LoopCycleMode.MINIMUM_CYCLE_BASIS,
            filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
        )
        self.assertIsInstance(res, LoopEntanglementResult)
        self.assertEqual(res.nr_of_cycles, 2)
        self.assertEqual(res.nr_of_linked_cycle_pairs, 1)
        self.assertEqual(len(res), 1)
        self.assertEqual(res.size(), 1)
        self.assertEqual(abs(res.linking_numbers[0]), 1)
        self.assertEqual(len(res.atom_pair_entanglements.pairs_of_atoms), 1)

        sim = MEHPSimulator(
            u_hopf,
            res.atom_pair_entanglements,
            crosslinker_type=2,
            entanglement_mode=EntanglementMode.MERGED_LINKS,
            assume_box_large_enough=False,
        )
        sim.run()
        self.assertGreater(sim.get_nr_of_links(), 0)

        # Reverse-wrapped poke (enters and exits in same halfspace -> Lk = 0)
        u_poke = Universe(20.0, 20.0, 20.0)
        poke_pts = [
            (2, 7.0, 10.0, 10.0),
            (1, 10.0, 7.0, 10.0),
            (1, 13.0, 10.0, 10.0),
            (1, 10.0, 13.0, 10.0),
            (2, 10.0, 10.0, 14.0),
            (1, 10.5, 10.0, 11.5),
            (1, 10.5, 10.0, 8.5),
            (1, 9.5, 10.0, 8.5),
            (1, 9.5, 10.0, 11.5),
        ]
        u_poke.add_atoms(
            list(range(1, len(poke_pts) + 1)),
            [p[0] for p in poke_pts],
            [p[1] for p in poke_pts],
            [p[2] for p in poke_pts],
            [p[3] for p in poke_pts],
            [0] * len(poke_pts),
            [0] * len(poke_pts),
            [0] * len(poke_pts),
        )
        u_poke.add_bonds(
            [1, 2, 3, 4, 5, 6, 7, 8, 9],
            [2, 3, 4, 1, 6, 7, 8, 9, 5],
        )
        self.assertEqual(
            len(u_poke.find_loop_entanglements([0, 1, 2, 3], [4, 5, 6, 7, 8])),
            0,
        )
        res_poke = detect_loop_entanglements(
            u_poke, crosslinker_type=2, max_cycle_order=6
        )
        self.assertGreaterEqual(res_poke.nr_of_unsigned_intersections, 2)
        self.assertEqual(res_poke.nr_of_linked_cycle_pairs, 0)
        self.assertEqual(len(res_poke), 0)


if __name__ == "__main__":
    unittest.main()
