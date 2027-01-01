import copy
import gc
import pickle
import unittest

import numpy as np

from pylimer_tools.calc.structure_analysis import (
    compute_effective_crosslinker_functionalities,
    compute_effective_crosslinker_functionality,
    measure_weight_fraction_of_soluble_material,
)
from pylimer_tools_cpp import (
    Box,
    Correlator,
    CrosslinkerUniverse,
    StrandCategory,
    Universe,
)


def make_universe(positions, types, bonds, box_length=10.0):
    universe = Universe(box_length, box_length, box_length)
    n = len(positions)
    x, y, z = (list(c) for c in zip(*positions))
    universe.add_atoms(list(range(1, n + 1)), types, x, y, z, [0] * n, [0] * n, [0] * n)
    if bonds:
        universe.add_bonds([a for a, _ in bonds], [b for _, b in bonds])
    return universe


class TestUniversePickle(unittest.TestCase):
    @unittest.skipUnless("__setstate__" in vars(Universe), "requires serialization")
    def test_pickle_and_copies_preserve_the_universe(self):
        positions = [(0.1 * i, 9.7 - 0.3 * i, 1.0 / (i + 1)) for i in range(30)]
        universe = make_universe(
            positions, [1, 2] * 15, [(i, i + 1) for i in range(1, 30)]
        )
        universe.set_timestep(300)
        # the serialized state is binary, i.e., in general not valid UTF-8
        self.assertIsInstance(universe.__getstate__()[0], bytes)
        copies = {
            "pickle": pickle.loads(pickle.dumps(universe)),
            "copy": copy.copy(universe),
            "deepcopy": copy.deepcopy(universe),
        }
        for name, restored in copies.items():
            with self.subTest(name):
                self.assertEqual(restored.get_timestep(), 300)
                self.assertEqual(restored.get_volume(), universe.get_volume())
                np.testing.assert_array_equal(
                    restored.get_atom_types(), universe.get_atom_types()
                )
                self.assertEqual(
                    [a.get_coordinates().tolist() for a in restored.get_atoms()],
                    [a.get_coordinates().tolist() for a in universe.get_atoms()],
                )
                for key, values in universe.get_bonds().items():
                    np.testing.assert_array_equal(restored.get_bonds()[key], values)

    @unittest.skipUnless("__setstate__" in vars(Universe), "requires serialization")
    def test_invalid_pickle_state_raises(self):
        with self.assertRaises(RuntimeError):
            Universe.__new__(Universe).__setstate__(())


class TestInternalCoordinates(unittest.TestCase):
    def test_displacements_point_from_first_to_second_argument(self):
        universe = make_universe([(1, 1, 1), (2, 3, 4)], [1, 1], [(1, 2)])
        for name, expected in (("dxs", 1.0), ("dys", 2.0), ("dzs", 3.0)):
            method = getattr(universe, "compute_" + name)
            result = method(atom_ids_from=[1], atom_ids_to=[2])
            self.assertIsInstance(result, np.ndarray)
            np.testing.assert_allclose(result, [expected])
        np.testing.assert_allclose(
            universe.compute_bond_displacements([1], [2]), [[1.0, 2.0, 3.0]]
        )

    def test_bond_vectors_respect_periodic_boundaries(self):
        universe = make_universe([(0.5, 0, 0), (9.5, 0, 0)], [1, 1], [(1, 2)])
        vectors = universe.compute_bond_vectors()
        self.assertEqual(vectors.shape, (1, 3))
        np.testing.assert_allclose(vectors, [[-1.0, 0.0, 0.0]])

    def test_bulk_results_are_arrays(self):
        universe = make_universe(
            [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)],
            [1, 1, 1, 1],
            [(1, 2), (2, 3), (3, 4)],
        )
        for values in (
            universe.compute_bond_lengths(),
            universe.compute_angles(),
            universe.compute_dihedral_angles(),
            universe.get_molecules(-1)[0].compute_bond_lengths(),
        ):
            self.assertIsInstance(values, np.ndarray)
        molecule = universe.get_molecules(-1)[0]
        expected_dtypes = {
            "edge_from": np.uint32,
            "edge_to": np.uint32,
            "edge_type": np.int32,
            "bond_from": np.int64,
            "bond_to": np.int64,
            "bond_type": np.int32,
            "angle_from": np.int64,
            "angle_via": np.int64,
            "angle_to": np.int64,
            "angle_type": np.int32,
            "dihedral_angle_from": np.int64,
            "dihedral_angle_via1": np.int64,
            "dihedral_angle_via2": np.int64,
            "dihedral_angle_to": np.int64,
            "dihedral_angle_type": np.int64,
        }
        for result in (
            molecule.get_bonds(),
            molecule.get_edges(),
            universe.get_bonds(),
            universe.get_edges(),
            universe.get_angles(),
            universe.get_dihedral_angles(),
            universe.detect_angles(),
            universe.detect_dihedral_angles(),
        ):
            for key, values in result.items():
                self.assertIsInstance(values, np.ndarray)
                self.assertEqual(values.dtype, expected_dtypes[key], msg=key)
                self.assertTrue(values.flags.writeable)
        for entity in (molecule, universe):
            np.testing.assert_array_equal(entity.get_bonds()["bond_from"], [1, 2, 3])
            np.testing.assert_array_equal(entity.get_bonds()["bond_to"], [2, 3, 4])
            np.testing.assert_array_equal(entity.get_edges()["edge_from"], [0, 1, 2])
            np.testing.assert_array_equal(entity.get_edges()["edge_to"], [1, 2, 3])
            self.assertIn(
                "dict[str, numpy.ndarray]",
                type(entity).get_edges.__doc__,
            )

        angles = universe.detect_dihedral_angles()
        universe.add_dihedral_angles(
            angles["dihedral_angle_from"],
            angles["dihedral_angle_via1"],
            angles["dihedral_angle_via2"],
            angles["dihedral_angle_to"],
            angles["dihedral_angle_type"],
        )
        self.assertEqual(len(universe.get_dihedral_angles()["dihedral_angle_from"]), 1)

        # the arrays own the memory taken over from C++
        bonds = [universe.get_bonds()["bond_to"] for _ in range(100)]
        lengths = universe.compute_bond_lengths()
        gc.collect()
        for bond_to in bonds:
            np.testing.assert_array_equal(bond_to, [2, 3, 4])
        np.testing.assert_allclose(lengths, 1.0)

        empty = Universe(1.0, 1.0, 1.0)
        self.assertEqual(empty.get_edges()["edge_from"].shape, (0,))
        self.assertEqual(empty.compute_bond_lengths().shape, (0,))
        np.testing.assert_allclose(
            np.abs(universe.compute_dihedral_angles()), [np.pi / 2]
        )


class TestEndToEnd(unittest.TestCase):
    def setUp(self):
        # one strand between the crosslinkers 1 and 2, one local primary loop
        self.universe = make_universe(
            [(0, 0, 0), (2, 0, 0), (1, 0, 0), (0, 1, 0), (0, 1, 1)],
            [2, 2, 1, 1, 1],
            [(1, 3), (3, 2), (1, 4), (4, 5), (5, 1)],
        )

    def test_zero_length_strands_count_everywhere(self):
        distances = self.universe.compute_end_to_end_distances()
        np.testing.assert_allclose(sorted(distances), [0.0, 2.0])
        self.assertEqual(self.universe.compute_end_to_end_vectors().shape, (2, 3))
        self.assertAlmostEqual(self.universe.compute_mean_end_to_end_distance(2), 1.0)
        self.assertAlmostEqual(
            self.universe.compute_mean_squared_end_to_end_distance(2), 2.0
        )
        stats = self.universe.compute_end_to_end_stats(category=StrandCategory.ALL)
        self.assertEqual(stats.nr_of_strands, 2)
        self.assertEqual(stats.nr_of_zero_length, 1)
        self.assertAlmostEqual(stats.mean_end_to_end_distance, 1.0)

    def test_stats_structs(self):
        for stats in (
            self.universe.compute_end_to_end_stats(),
            self.universe.compute_bond_length_stats(),
        ):
            restored = pickle.loads(pickle.dumps(stats))
            self.assertEqual(restored, stats)
            self.assertIn(type(stats).__name__ + "(", repr(stats))
        self.assertNotIsInstance(StrandCategory.ALL, int)

    def test_crosslinker_universe_is_validated(self):
        cu = CrosslinkerUniverse()
        cu.strand_from = [0]
        cu.strand_to = [1]
        cu.beads_in_strand = [3]
        cu.strand_bead_type = [1]
        with self.assertRaises(ValueError):
            cu.compute_end_to_end_stats(Box(10.0, 10.0, 10.0))
        with self.assertRaises(ValueError):
            cu.classify_strand(0)


class TestStructure(unittest.TestCase):
    def test_missing_mass_raises_value_error(self):
        universe = make_universe([(0, 0, 0), (1, 0, 0)], [1, 2], [(1, 2)])
        universe.set_masses({1: 1.0})
        with self.assertRaisesRegex(ValueError, "atom type 2"):
            universe.compute_weight_fractions()
        with self.assertRaisesRegex(ValueError, "atom type 2"):
            universe.get_molecules(-1)[0].compute_squared_radius_of_gyration()

    def test_soluble_fraction(self):
        universe = make_universe(
            [(0, 0, 0), (1, 0, 0), (2, 0, 0), (5, 5, 5)],
            [1, 1, 1, 1],
            [(1, 2), (2, 3)],
        )
        universe.set_masses({1: 2.0})
        np.testing.assert_allclose(universe.get_cluster_masses(), [6.0, 2.0])
        self.assertAlmostEqual(
            measure_weight_fraction_of_soluble_material(universe), 0.25
        )

    def test_self_bonds_are_treated_alike_by_both_functionalities(self):
        universe = make_universe([(0, 0, 0), (1, 0, 0)], [2, 1], [])
        universe.add_bonds(2, [1, 1], [2, 1], [1, 1], False, False)
        self.assertEqual(compute_effective_crosslinker_functionalities(universe), [1])
        self.assertEqual(compute_effective_crosslinker_functionality(universe), 1.0)


class TestCorrelatorApi(unittest.TestCase):
    def test_results_are_never_stale(self):
        correlator = Correlator()
        self.assertEqual(len(correlator.times), 0)
        correlator.add(1.0)
        np.testing.assert_allclose(correlator.correlation, [1.0])
        correlator.add(3.0)
        np.testing.assert_allclose(correlator.times, [0.0, 1.0])
        np.testing.assert_allclose(correlator.correlation, [5.0, 3.0])
        times, centered = correlator.evaluate(subtract_squared_mean=True)
        np.testing.assert_allclose(times, [0.0, 1.0])
        np.testing.assert_allclose(centered, [1.0, -1.0])
        with self.assertRaises(TypeError):
            correlator.add(1.0, level=1)

    def test_p_must_be_multiple_of_m(self):
        with self.assertRaises(ValueError):
            Correlator(num_correlators=4, p=16, m=3)


if __name__ == "__main__":
    unittest.main()
