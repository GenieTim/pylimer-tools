#!/usr/bin/env python
import os
import statistics
import tempfile
import unittest

from click.testing import CliRunner

from pylimer_tools.analyse_networks import cli as analyse_networks_cli
from pylimer_tools.basic_lammps_structure_stats import cli as basic_stats_cli
from pylimer_tools.displace_randomly import cli as displace_randomly_cli
from pylimer_tools.generate_network import cli as generate_network_cli
from pylimer_tools.generate_network import crosslink_type, generate_structure
from pylimer_tools.io.bead_spring_parameter_provider import (
    ParameterType,
    get_parameters_for_polymer,
)
from pylimer_tools.io.read_lammps_output_file import read_data_file
from pylimer_tools_cpp import (
    EntanglementMode,
    HookeanForceEvaluator,
    MEHPLinearSolverConfig,
    MEHPSimulator,
    SLESolver,
    SlipMode,
)


class TestCliAndGenerate(unittest.TestCase):
    def test_generate_structure_and_bond_length_stats_equivalence(self) -> None:
        params = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)
        universe = generate_structure(
            params=params,
            target_p=0.8,
            n_chains_crosslinkers=20,
            target_f=4,
            n_chains_1=40,
            n_beads_per_chain_1=10,
        )
        self.assertEqual(universe.get_nr_of_atoms(), 40 * 10 + 20)

        bond_stats = universe.compute_bond_length_stats()
        bond_lengths = universe.compute_bond_lengths()
        self.assertEqual(bond_stats.nr_of_bonds, len(bond_lengths))
        self.assertAlmostEqual(
            bond_stats.mean_squared_bond_length,
            statistics.mean(bl**2 for bl in bond_lengths),
            places=6,
        )
        self.assertAlmostEqual(
            bond_stats.mean_bond_length,
            statistics.mean(bond_lengths),
            places=6,
        )
        self.assertAlmostEqual(bond_stats.min_bond_length, min(bond_lengths), places=6)
        self.assertAlmostEqual(bond_stats.max_bond_length, max(bond_lengths), places=6)

    def test_cli_generate_network_documented_example_is_reproducible(self) -> None:
        arguments = [
            "--polymer-name",
            "PDMS",
            "--target-p",
            "0.8",
            "--n-chains-crosslinkers",
            "100",
            "--n-chains-1",
            "200",
            "--n-beads-per-chain-1",
            "40",
            "--seed",
            "1",
        ]
        runner = CliRunner()
        with tempfile.TemporaryDirectory() as tmpdir:
            contents = []
            for name in ("first.dat", "second.dat"):
                target = os.path.join(tmpdir, name)
                result = runner.invoke(
                    generate_network_cli, arguments + ["--target-file", target]
                )
                self.assertEqual(result.exit_code, 0, result.output)
                universe = read_data_file(target)
                self.assertEqual(universe.get_nr_of_atoms(), 200 * 40 + 100)
                contents.append(
                    [
                        (atom.get_id(), atom.get_x(), atom.get_y(), atom.get_z())
                        for atom in universe.get_atoms()
                    ]
                )
            self.assertEqual(contents[0], contents[1])

    def test_generate_structure_rejects_chains_without_beads(self) -> None:
        params = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)
        with self.assertRaises(ValueError):
            generate_structure(
                params=params, target_p=0.8, n_chains_crosslinkers=10, n_chains_1=20
            )

    def test_generate_structure_warns_about_non_gaussian_bond_length(self) -> None:
        params = get_parameters_for_polymer("PDMS", ParameterType.KG_LJ)
        with self.assertWarnsRegex(UserWarning, "Gaussian"):
            generate_structure(
                params=params,
                target_p=0.8,
                n_chains_crosslinkers=50,
                n_chains_1=100,
                n_beads_per_chain_1=10,
                seed=1,
            )

    def test_generate_structure_target_wsol(self) -> None:
        params = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)

        # Target w_sol = 0.2
        universe = generate_structure(
            params=params,
            target_wsol=0.2,
            n_chains_crosslinkers=250,
            target_f=4,
            n_chains_1=500,
            n_beads_per_chain_1=10,
        )
        self.assertEqual(universe.get_nr_of_atoms(), 500 * 10 + 250)
        sim = MEHPSimulator(
            universe,
            crosslinker_type=crosslink_type,
            entanglement_mode=EntanglementMode.NONE,
        )
        sim.set_force_evaluator(HookeanForceEvaluator(1.0))
        cfg = MEHPLinearSolverConfig()
        cfg.solver = SLESolver.DEFAULT
        cfg.slip_mode = SlipMode.FIXED
        sim.run(cfg)
        self.assertAlmostEqual(sim.get_soluble_weight_fraction(), 0.2, delta=0.05)

        # Target w_sol = 0.0 (zero target handled gracefully via abs_tol)
        universe_zero = generate_structure(
            params=params,
            target_wsol=0.0,
            n_chains_crosslinkers=100,
            target_f=4,
            n_chains_1=200,
            n_beads_per_chain_1=10,
        )
        sim_zero = MEHPSimulator(
            universe_zero,
            crosslinker_type=crosslink_type,
            entanglement_mode=EntanglementMode.NONE,
        )
        sim_zero.set_force_evaluator(HookeanForceEvaluator(1.0))
        sim_zero.run(cfg)
        self.assertAlmostEqual(sim_zero.get_soluble_weight_fraction(), 0.0, delta=0.05)

        # remove_wsol=True skips validation against pre-removal target_wsol
        universe_removed = generate_structure(
            params=params,
            target_wsol=0.2,
            n_chains_crosslinkers=100,
            target_f=4,
            n_chains_1=200,
            n_beads_per_chain_1=10,
            remove_wsol=True,
        )
        self.assertLess(universe_removed.get_nr_of_atoms(), 200 * 10 + 100)

        # Excess solvent prevents reaching target_wsol -> validation raises ValueError
        with self.assertRaises(ValueError):
            generate_structure(
                params=params,
                target_wsol=0.05,
                n_chains_crosslinkers=100,
                target_f=4,
                n_chains_1=100,
                n_beads_per_chain_1=10,
                n_solvent_chains=100,
                n_beads_per_solvent_chain=10,
            )

    def test_generate_network_cli(self) -> None:
        runner = CliRunner()
        help_res = runner.invoke(generate_network_cli, ["--help"])
        self.assertEqual(help_res.exit_code, 0)
        self.assertIn("--n-chains-crosslinkers", help_res.output)

        with tempfile.TemporaryDirectory() as tmpdir:
            out_file = os.path.join(tmpdir, "network.dat")

            # Missing target-p / target-wsol should fail cleanly
            err_res = runner.invoke(generate_network_cli, ["--target-file", out_file])
            self.assertNotEqual(err_res.exit_code, 0)

            res = runner.invoke(
                generate_network_cli,
                [
                    "--polymer-name",
                    "PDMS",
                    "--parameter-type",
                    "GAUSSIAN",
                    "--target-p",
                    "0.8",
                    "--n-chains-crosslinkers",
                    "20",
                    "--n-chains-1",
                    "40",
                    "--n-beads-per-chain-1",
                    "10",
                    "--target-file",
                    out_file,
                ],
            )
            self.assertEqual(res.exit_code, 0, msg=res.output)
            self.assertTrue(os.path.exists(out_file))

            universe = read_data_file(out_file)
            self.assertEqual(universe.get_nr_of_atoms(), 40 * 10 + 20)

    def test_analyse_networks_cli(self) -> None:
        runner = CliRunner()
        help_res = runner.invoke(analyse_networks_cli, ["--help"])
        self.assertEqual(help_res.exit_code, 0)
        self.assertIn("--parameter-type", help_res.output)

        with tempfile.TemporaryDirectory() as tmpdir:
            net_file = os.path.join(tmpdir, "network.dat")
            gen_res = runner.invoke(
                generate_network_cli,
                [
                    "--polymer-name",
                    "PDMS",
                    "--parameter-type",
                    "GAUSSIAN",
                    "--target-p",
                    "0.8",
                    "--n-chains-crosslinkers",
                    "20",
                    "--n-chains-1",
                    "40",
                    "--n-beads-per-chain-1",
                    "10",
                    "--target-file",
                    net_file,
                ],
            )
            self.assertEqual(gen_res.exit_code, 0, msg=gen_res.output)

            res = runner.invoke(
                analyse_networks_cli,
                [
                    "--polymer-name",
                    "PDMS",
                    "--parameter-type",
                    "GAUSSIAN",
                    net_file,
                ],
            )
            self.assertEqual(res.exit_code, 0, msg=res.output)
            self.assertIn("Processing 1 files", res.output)
            self.assertIn("Bond length b:", res.output)
            self.assertIn("crosslinker conversion p_A = 0.8,", res.output)
            self.assertIn("Shear Modulus [MPa]:", res.output)
            self.assertIn("w_sol =", res.output)
            self.assertIn(
                "Units used (si-pdms): Length: nanometer, Shear Modulus: MPa",
                res.output,
            )
            self.assertIn("nanometer^2", res.output)
            self.assertNotIn("Arbitrary units used", res.output)

            res_lj = runner.invoke(
                analyse_networks_cli,
                [
                    "--polymer-name",
                    "PDMS",
                    "--parameter-type",
                    "KG_LJ",
                    net_file,
                ],
            )
            self.assertEqual(res_lj.exit_code, 0, msg=res_lj.output)
            self.assertIn("u^3", res_lj.output)
            self.assertIn("u^2", res_lj.output)
            self.assertNotIn("nanometer^3", res_lj.output)
            self.assertIn(
                "Units used (kg-lj-pdms): 1 simulation length unit =",
                res_lj.output,
            )
            self.assertIn("Shear Modulus: MPa", res_lj.output)
            self.assertNotIn("Arbitrary units used", res_lj.output)

    def test_basic_lammps_structure_stats_cli(self) -> None:
        runner = CliRunner()
        help_res = runner.invoke(basic_stats_cli, ["--help"])
        self.assertEqual(help_res.exit_code, 0)

        with tempfile.TemporaryDirectory() as tmpdir:
            net_file = os.path.join(tmpdir, "network.dat")
            gen_res = runner.invoke(
                generate_network_cli,
                [
                    "--polymer-name",
                    "PDMS",
                    "--parameter-type",
                    "GAUSSIAN",
                    "--target-p",
                    "0.8",
                    "--n-chains-crosslinkers",
                    "20",
                    "--n-chains-1",
                    "40",
                    "--n-beads-per-chain-1",
                    "10",
                    "--target-file",
                    net_file,
                ],
            )
            self.assertEqual(gen_res.exit_code, 0, msg=gen_res.output)

            res = runner.invoke(basic_stats_cli, [net_file])
            self.assertEqual(res.exit_code, 0, msg=res.output)
            self.assertIn("Processing 1 files", res.output)
            self.assertIn("Mean bond length:", res.output)
            self.assertIn("Mean end to end distance:", res.output)

    def test_displace_randomly_cli(self) -> None:
        runner = CliRunner()
        help_res = runner.invoke(displace_randomly_cli, ["--help"])
        self.assertEqual(help_res.exit_code, 0)

        with tempfile.TemporaryDirectory() as tmpdir:
            net_file = os.path.join(tmpdir, "network.dat")
            gen_res = runner.invoke(
                generate_network_cli,
                [
                    "--polymer-name",
                    "PDMS",
                    "--parameter-type",
                    "GAUSSIAN",
                    "--target-p",
                    "0.8",
                    "--n-chains-crosslinkers",
                    "10",
                    "--n-chains-1",
                    "20",
                    "--n-beads-per-chain-1",
                    "5",
                    "--target-file",
                    net_file,
                ],
            )
            self.assertEqual(gen_res.exit_code, 0, msg=gen_res.output)

            res = runner.invoke(displace_randomly_cli, [net_file, "0.25"])
            self.assertEqual(res.exit_code, 0, msg=res.output)

            displaced_file = os.path.join(tmpdir, "random-displaced-network.dat")
            self.assertTrue(os.path.exists(displaced_file))
            displaced_universe = read_data_file(displaced_file)
            self.assertEqual(displaced_universe.get_nr_of_atoms(), 20 * 5 + 10)


if __name__ == "__main__":
    unittest.main()
