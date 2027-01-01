import unittest

import pandas as pd

from pylimer_tools_cpp import Universe


class UniverseUsingTestCase(unittest.TestCase):
    universe: Universe
    small_universe: Universe
    saturated_universe: Universe

    # The system looks like this (in terms of bonds, not 3D placement):
    # 1-2-3-*6
    # |      |
    # *7-5---|
    # 8
    #
    # *4
    atoms = pd.DataFrame(
        [
            {"id": 1, "nx": 1, "ny": 1, "nz": 1, "type": 1, "x": 1, "y": 1, "z": 1},
            {"id": 2, "nx": 1, "ny": 1, "nz": 1, "type": 1, "x": 2, "y": 1, "z": 1},
            {"id": 3, "nx": 1, "ny": 1, "nz": 1, "type": 1, "x": 3, "y": 1, "z": 1},
            {"id": 4, "nx": 1, "ny": 1, "nz": 1, "type": 2, "x": 2, "y": 2, "z": 1},
            {"id": 5, "nx": 1, "ny": 1, "nz": 1, "type": 1, "x": 1, "y": 3, "z": 1},
            {"id": 6, "nx": 1, "ny": 1, "nz": 1, "type": 2, "x": 1, "y": 1, "z": 2},
            {"id": 7, "nx": 1, "ny": 1, "nz": 1, "type": 2, "x": 1, "y": 1, "z": 3},
            {"id": 8, "nx": 1, "ny": 1, "nz": 1, "type": 1, "x": 2, "y": 2, "z": 2},
        ]
    )
    bonds = pd.DataFrame(
        [
            {"to": 1, "bondFrom": 2},
            {"to": 3, "bondFrom": 2},
            {"to": 5, "bondFrom": 6},
            {"to": 1, "bondFrom": 7},
            {"to": 5, "bondFrom": 7},
            {"to": 3, "bondFrom": 6},
            {"to": 7, "bondFrom": 8},
        ]
    )

    """
    This system looks like:

    1-2-3

    *7-*6-5
    """
    small_atoms = pd.DataFrame(
        [
            {"id": 1, "nx": 1, "ny": 1, "nz": 1, "type": 1, "x": 1, "y": 1, "z": 1},
            {"id": 2, "nx": 1, "ny": 1, "nz": 1, "type": 1, "x": 2, "y": 1, "z": 1},
            {"id": 3, "nx": 1, "ny": 1, "nz": 1, "type": 1, "x": 3, "y": 1, "z": 1},
            {"id": 5, "nx": 1, "ny": 1, "nz": 1, "type": 1, "x": 1, "y": 3, "z": 1},
            {"id": 6, "nx": 1, "ny": 1, "nz": 1, "type": 2, "x": 1, "y": 1, "z": 2},
            {"id": 7, "nx": 1, "ny": 1, "nz": 1, "type": 2, "x": 1, "y": 1, "z": 3},
        ]
    )
    small_bonds = pd.DataFrame(
        [
            {"to": 1, "bondFrom": 2},
            {"to": 3, "bondFrom": 2},
            {"to": 5, "bondFrom": 6},
            {"to": 6, "bondFrom": 7},
        ]
    )

    def setUp(self):
        # Universe 1: empy
        self.empty_universe = Universe(10, 10, 10)
        # Universe 2: small (5 atoms), barely connected in two chains
        self.small_universe = Universe(10, 10, 10)
        self.small_universe.add_atoms(
            self.small_atoms["id"],
            self.small_atoms["type"],
            self.small_atoms["x"],
            self.small_atoms["y"],
            self.small_atoms["z"],
            self.small_atoms["nx"],
            self.small_atoms["ny"],
            self.small_atoms["nz"],
        )
        self.small_universe.add_bonds(
            self.small_bonds["bondFrom"], self.small_bonds["to"]
        )
        # Universe 3: very unsaturated
        self.universe = Universe(10, 10, 10)
        self.universe.add_atoms(
            self.atoms["id"],
            self.atoms["type"],
            self.atoms["x"],
            self.atoms["y"],
            self.atoms["z"],
            self.atoms["nx"],
            self.atoms["ny"],
            self.atoms["nz"],
        )
        self.universe.add_bonds(self.bonds["bondFrom"], self.bonds["to"])
        # an additional larger test universe where the stoichiometric imbalance is < 1
        # even when imposing a crosslinker functionality of 1
        # in essence, it is one loop around 4 plus a connection to 6.
        self.saturated_universe = Universe(10, 10, 10)
        self.saturated_atoms = pd.concat(
            [
                self.atoms,
                pd.DataFrame(
                    [
                        {
                            "id": 9,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 10,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 11,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 12,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 13,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 14,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 15,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 16,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 17,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 18,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 19,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                        {
                            "id": 20,
                            "type": 1,
                            "nx": 1,
                            "ny": 1,
                            "nz": 1,
                            "x": 1,
                            "y": 1,
                            "z": 1,
                        },
                    ]
                ),
            ]
        )
        self.saturated_bonds = pd.concat(
            [
                self.bonds,
                pd.DataFrame(
                    [
                        {"to": 9, "bondFrom": 4},
                        {"to": 10, "bondFrom": 9},
                        {"to": 11, "bondFrom": 10},
                        {"to": 12, "bondFrom": 11},
                        {"to": 13, "bondFrom": 12},
                        {"to": 4, "bondFrom": 13},
                        {"to": 14, "bondFrom": 4},
                        {"to": 15, "bondFrom": 14},
                        {"to": 16, "bondFrom": 15},
                        {"to": 17, "bondFrom": 16},
                        {"to": 18, "bondFrom": 17},
                        {"to": 19, "bondFrom": 18},
                        {"to": 20, "bondFrom": 19},
                        {"to": 6, "bondFrom": 20},
                    ]
                ),
            ]
        )
        self.assertIsInstance(self.saturated_atoms, pd.DataFrame)
        self.saturated_universe = self.add_atom_bond_data(
            self.saturated_universe, self.saturated_atoms, self.saturated_bonds
        )

    def add_atom_bond_data(
        self, universe: Universe, atom_data: pd.DataFrame, bond_data: pd.DataFrame
    ) -> Universe:
        universe.add_atoms(
            atom_data["id"].tolist(),
            atom_data["type"].tolist(),
            atom_data["x"].tolist(),
            atom_data["y"].tolist(),
            atom_data["z"].tolist(),
            atom_data["nx"].tolist(),
            atom_data["ny"].tolist(),
            atom_data["nz"].tolist(),
        )
        universe.add_bonds(bond_data["bondFrom"].tolist(), bond_data["to"].tolist())
        return universe
