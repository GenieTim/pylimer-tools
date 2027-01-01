#!/usr/bin/env python

import pickle
import unittest

import numpy as np
import pandas as pd

from pylimer_tools_cpp import Box, ShearPlane, Universe


class TestEntityCalculations(unittest.TestCase):
    def test_universe(self):
        universe = Universe(10, 10, 10)
        self.assertIsInstance(universe, Universe)
        self.assertEqual(universe.get_volume(), 10 * 10 * 10)
        universe.set_box(Box(1, 1, 1))
        self.assertEqual(universe.get_volume(), 1)
        universe.set_box_lengths(100, 1, 1)
        self.assertEqual(universe.get_volume(), 100 * 1 * 1)

    def test_compute_mean_bond_len(self):
        base_atom = {
            "id": 1,
            "x": 0,
            "y": 0,
            "z": 0,
            "nx": 0,
            "ny": 0,
            "nz": 0,
            "type": 1,
        }

        bonds_df = pd.DataFrame([{"to": 2, "from": 1}, {"to": 3, "from": 2}])

        for dir in ["x", "y", "z"]:
            second_atom = base_atom.copy()
            second_atom[dir] = 1
            second_atom["id"] = 2

            third_atom = base_atom.copy()
            third_atom[dir] = 2
            third_atom["id"] = 3

            coords_df = pd.DataFrame([third_atom, second_atom, base_atom])
            universe = Universe(2, 2, 2)
            universe.add_atoms(
                coords_df["id"].tolist(),
                coords_df["type"].tolist(),
                coords_df["x"].tolist(),
                coords_df["y"].tolist(),
                coords_df["z"].tolist(),
                coords_df["nx"].tolist(),
                coords_df["ny"].tolist(),
                coords_df["nz"].tolist(),
            )
            universe.add_bonds(bonds_df["from"].tolist(), bonds_df["to"].tolist())
            self.assertEqual(len(universe.get_molecules(-1)), 1)
            molecule = universe.get_molecules(-1)[0]
            self.assertEqual(molecule.get_nr_of_atoms(), 3)
            self.assertEqual(molecule.get_nr_of_bonds(), 2)
            self.assertEqual(np.mean(molecule.compute_bond_lengths()), 1)

    def test_compute_end_to_end_distance(self):
        base_atom = {
            "id": 1,
            "x": 0,
            "y": 0,
            "z": 0,
            "nx": 0,
            "ny": 0,
            "nz": 0,
            "type": 1,
        }
        universe = Universe(1, 1, 1)
        coords_df = pd.DataFrame([base_atom])
        bonds_df = pd.DataFrame([], columns=["to", "bondFrom"])
        universe.add_atoms(
            coords_df["id"].tolist(),
            coords_df["type"].tolist(),
            coords_df["x"].tolist(),
            coords_df["y"].tolist(),
            coords_df["z"].tolist(),
            coords_df["nx"].tolist(),
            coords_df["ny"].tolist(),
            coords_df["nz"].tolist(),
        )
        universe.add_bonds(bonds_df["bondFrom"].tolist(), bonds_df["to"].tolist())
        molecules = universe.get_molecules(-1)
        self.assertEqual(len(molecules), 1)
        self.assertEqual(molecules[0].compute_end_to_end_distance(), 0)
        atoms = []
        for i in range(3):
            new_atom = base_atom.copy()
            new_atom["id"] = i
            atoms.append(new_atom)
        universe = Universe(1, 1, 1)
        coords_df = pd.DataFrame(atoms)
        bonds_df = pd.DataFrame(
            [
                {"to": 1, "bondFrom": 0},
                {"to": 2, "bondFrom": 1},
                {"to": 0, "bondFrom": 2},
            ]
        )
        universe.add_atoms(
            coords_df["id"].tolist(),
            coords_df["type"].tolist(),
            coords_df["x"].tolist(),
            coords_df["y"].tolist(),
            coords_df["z"].tolist(),
            coords_df["nx"].tolist(),
            coords_df["ny"].tolist(),
            coords_df["nz"].tolist(),
        )
        universe.add_bonds(bonds_df["bondFrom"].tolist(), bonds_df["to"].tolist())
        molecules = universe.get_molecules(-1)
        self.assertEqual(len(molecules), 1)
        self.assertRaises(
            RuntimeError, lambda: molecules[0].compute_end_to_end_distance()
        )

    def test_compute_distance_through_periodic_image(self):
        base_atom = {
            "id": 1,
            "x": 0,
            "y": 0,
            "z": 0,
            "nx": 0,
            "ny": 0,
            "nz": 0,
            "type": 1,
        }
        for dir in ["x", "y", "z"]:
            second_atom = base_atom.copy()
            second_atom[dir] = 1
            second_atom["id"] = 2
            second_atom["n" + dir] = 1
            universe = Universe(1, 1, 1)
            coords_df = pd.DataFrame([base_atom, second_atom])
            bonds_df = pd.DataFrame([{"to": 1, "bondFrom": 2}])
            universe.add_atoms(
                coords_df["id"].tolist(),
                coords_df["type"].tolist(),
                coords_df["x"].tolist(),
                coords_df["y"].tolist(),
                coords_df["z"].tolist(),
                coords_df["nx"].tolist(),
                coords_df["ny"].tolist(),
                coords_df["nz"].tolist(),
            )
            universe.add_bonds(bonds_df["bondFrom"].tolist(), bonds_df["to"].tolist())
            self.assertEqual(len(universe.get_molecules(-1)), 1)
            self.assertEqual(
                0.0, np.mean(universe.get_molecules(-1)[0].compute_bond_lengths())
            )

    def test_box_vector_methods_accept_any_layout_and_keep_the_input(self) -> None:
        box = Box(10.0, 10.0, 10.0)
        new_box = Box(11.0, 9.0, 10.5)
        buffer = np.linspace(-20.0, 20.0, 24)
        contiguous = buffer[::2].copy()
        read_only = contiguous.copy()
        read_only.setflags(write=False)
        for method in (
            lambda values: box.adjust_positions_to(values, new_box),
            lambda values: box.adjust_vectors_to(values, new_box),
            box.apply_pbc,
            box.get_offset,
        ):
            expected = method(contiguous)
            np.testing.assert_array_equal(contiguous, buffer[::2])
            for values in (buffer[::2], read_only, contiguous.tolist()):
                np.testing.assert_array_equal(method(values), expected)
            np.testing.assert_array_equal(buffer, np.linspace(-20.0, 20.0, 24))
            integers = np.arange(12)
            np.testing.assert_array_equal(
                method(integers), method(integers.astype(np.float64))
            )
            with self.assertRaises(TypeError):
                method(contiguous.reshape(-1, 3))

    def test_triclinic_box_pickle_and_universe_operations(self) -> None:
        b_ortho = Box(10.0, 10.0, 10.0)
        b_tri = Box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0, 2.5, -1.5, 1.0)
        rotation = np.array([[0.8, -0.6, 0.0], [0.6, 0.8, 0.0], [0.0, 0.0, 1.0]])
        b_gen = b_tri.deformed_by(rotation)

        for box in (
            b_ortho,
            b_ortho.with_simple_shear(1.2, ShearPlane.XY),
            b_tri,
            b_gen,
        ):
            rt = pickle.loads(pickle.dumps(box))
            self.assertEqual(rt, box)
            self.assertAlmostEqual(rt.get_volume(), box.get_volume(), places=10)

        u = Universe(b_ortho)
        u.add_atoms(
            [1, 2],
            [1, 1],
            [1.0, 9.0],
            [2.0, 8.0],
            [3.0, 3.0],
            [0, 0],
            [0, 0],
            [0, 0],
        )
        u.add_bonds([1], [2])
        u.set_box(b_gen, True)
        self.assertEqual(u.get_box(), b_gen)
        vec = u.get_atom(1).compute_vector_to(u.get_atom(2), b_gen)
        np.testing.assert_allclose(
            [
                u.compute_dxs([1], [2])[0],
                u.compute_dys([1], [2])[0],
                u.compute_dzs([1], [2])[0],
            ],
            vec,
            atol=1e-12,
        )
        self.assertFalse(u.has_infinite_strand(2, 5))
        self.assertFalse(b_gen.is_valid_offset([float("nan"), 0.0, 0.0]))
        self.assertFalse(b_gen.is_valid_offset([float("inf"), 0.0, 0.0]))

        u_scale = Universe(10.0, 10.0, 10.0)
        u_scale.add_atoms([1], [1], [2.0], [3.0], [4.0], [0], [0], [0])
        u_scale.set_box_lengths(20.0, 30.0, 40.0, True)
        np.testing.assert_allclose(
            u_scale.get_atom(1).get_coordinates(), [4.0, 9.0, 16.0], atol=1e-12
        )


if __name__ == "__main__":
    unittest.main()
