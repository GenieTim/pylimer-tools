#!/usr/bin/env python
from dataclasses import FrozenInstanceError
import math
import os
import statistics
import tempfile
import unittest

from click.testing import CliRunner, Result

from pylimer_tools.analyse_networks import cli as analyse_networks_cli
from pylimer_tools.basic_lammps_structure_stats import cli as basic_stats_cli
from pylimer_tools.displace_randomly import cli as displace_randomly_cli
from pylimer_tools.generate_network import (
    NetworkGenerationConfig,
    cli as generate_network_cli,
    crosslink_type,
    generate_structure,
    is_active_network,
    prepare_structure_generation,
)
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

    def test_generated_bonds_have_gaussian_statistics(self) -> None:
        params = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)
        universe = generate_structure(
            params=params,
            target_p=0.9,
            n_chains_crosslinkers=250,
            n_chains_1=500,
            n_beads_per_chain_1=50,
            seed=1,
        )
        lengths = universe.compute_bond_lengths()
        mean_square = statistics.fmean(b**2 for b in lengths)
        expected_mean_square = (
            params.get("<b^2>").to(params.get("distance_units") ** 2).magnitude
        )
        self.assertAlmostEqual(mean_square / expected_mean_square, 1.0, delta=0.05)
        # <b>^2 / <b^2> = 8 / (3 pi) and <b^4> / <b^2>^2 = 5 / 3 for Gaussian bonds
        self.assertAlmostEqual(
            statistics.fmean(lengths) ** 2 / mean_square,
            8.0 / (3.0 * math.pi),
            delta=0.01,
        )
        self.assertAlmostEqual(
            statistics.fmean(b**4 for b in lengths) / mean_square**2,
            5.0 / 3.0,
            delta=0.07,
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

    def _assert_clean_cli_error(self, result: Result) -> None:
        self.assertNotEqual(result.exit_code, 0, msg=result.output)
        self.assertIsInstance(result.exception, SystemExit)
        self.assertNotIn("Traceback", result.output)
        self.assertTrue(result.output.strip(), msg="Expected helpful error message")

    def test_network_generation_config_defaults_and_immutability(self) -> None:
        cfg = NetworkGenerationConfig()
        self.assertIsNone(cfg.target_p)
        self.assertIsNone(cfg.target_wsol)
        self.assertEqual(cfg.n_chains_crosslinkers, 0)
        self.assertEqual(cfg.target_f, 4)
        self.assertEqual(cfg.n_solvent_chains, 0)
        self.assertEqual(cfg.n_beads_per_solvent_chain, 0)
        self.assertEqual(cfg.n_chains_1, 1000)
        self.assertEqual(cfg.n_beads_per_chain_1, 0)
        self.assertEqual(cfg.n_chains_2, 0)
        self.assertEqual(cfg.n_beads_per_chain_2, 0)
        self.assertEqual(cfg.n_mono_chains, 0)
        self.assertEqual(cfg.n_mono_beads_per_chain, 0)
        self.assertEqual(cfg.n_beads_per_xlink, 1)
        self.assertFalse(cfg.remove_wsol)
        self.assertFalse(cfg.functionalize_discrete)
        self.assertFalse(cfg.disable_primary_loops)
        self.assertFalse(cfg.disable_secondary_loops)
        self.assertEqual(cfg.z_score_std_mult, 3.0)
        self.assertIsNone(cfg.seed)
        self.assertFalse(cfg.relax_crosslinks)

        with self.assertRaises(FrozenInstanceError):
            cfg.target_f = 3  # type: ignore[misc]

    def test_network_generation_config_validation(self) -> None:
        base_kwargs = {
            "target_p": 0.8,
            "n_chains_crosslinkers": 10,
            "n_chains_1": 20,
            "n_beads_per_chain_1": 10,
        }
        NetworkGenerationConfig(**base_kwargs).validate()

        invalid_cases: list[dict[str, object]] = [
            {"target_p": None, "target_wsol": None},
            {"target_p": 0.8, "target_wsol": 0.2},
            {"target_p": -0.1},
            {"target_p": 1.1},
            {"target_p": float("nan")},
            {"target_p": None, "target_wsol": -0.01},
            {"target_p": None, "target_wsol": 1.5},
            {"target_p": None, "target_wsol": float("inf")},
            {"n_beads_per_xlink": 0},
            {"n_beads_per_xlink": -2},
            {"target_f": 0},
            {"target_f": -4},
            {"target_f": float("nan")},
            {"target_f": 2.5, "n_beads_per_xlink": 1},
            {"target_f": 0, "n_beads_per_xlink": 5, "functionalize_discrete": True},
            {"n_chains_crosslinkers": -1},
            {"n_chains_crosslinkers": 0},
            {"n_chains_1": -1},
            {"n_beads_per_chain_1": 0},
            {"n_chains_2": 5, "n_beads_per_chain_2": 0},
            {"n_solvent_chains": 5, "n_beads_per_solvent_chain": 0},
            {"n_mono_chains": 5, "n_mono_beads_per_chain": 0},
            {"n_beads_per_chain_2": -3},
            {"z_score_std_mult": 0.0},
            {"z_score_std_mult": -1.0},
            {"z_score_std_mult": float("nan")},
            {"seed": -1},
            {"seed": 2**32},
        ]
        for overrides in invalid_cases:
            kwargs = dict(base_kwargs)
            kwargs.update(overrides)
            with self.subTest(overrides=overrides):
                with self.assertRaises(ValueError):
                    NetworkGenerationConfig(**kwargs).validate()  # type: ignore[arg-type]

        # Total beads == 0 (even without linking)
        with self.assertRaises(ValueError):
            NetworkGenerationConfig(
                target_p=0.0, n_chains_crosslinkers=0, n_chains_1=0
            ).validate()

        # Float target_f with n_beads_per_xlink > 1 and functionalize_discrete=True is valid
        params = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)
        float_f_cfg = NetworkGenerationConfig(
            target_p=0.5,
            n_chains_crosslinkers=5,
            n_beads_per_xlink=4,
            target_f=2.5,
            functionalize_discrete=True,
            n_chains_1=10,
            n_beads_per_chain_1=6,
            seed=1,
        )
        float_f_cfg.validate()
        generator = prepare_structure_generation(params=params, config=float_f_cfg)
        self.assertGreater(generator.get_nr_of_atoms(), 0)

    def test_more_functional_groups_than_beads(self) -> None:
        params = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)
        for functionalize_discrete in (True, False):
            with self.subTest(functionalize_discrete=functionalize_discrete):
                config = NetworkGenerationConfig(
                    target_p=0.9,
                    n_chains_crosslinkers=50,
                    n_beads_per_xlink=2,
                    target_f=4,
                    functionalize_discrete=functionalize_discrete,
                    n_chains_1=100,
                    n_beads_per_chain_1=6,
                    seed=1,
                )
                generator = prepare_structure_generation(params=params, config=config)
                self.assertEqual(generator.get_nr_of_atoms(), 50 * 2 + 100 * 6)

    def test_generate_without_crosslinkers(self) -> None:
        params = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)
        for target in ({"target_p": 0.0}, {"target_wsol": 1.0}):
            for n_beads_per_xlink in (1, 4):
                with self.subTest(target=target, n_beads_per_xlink=n_beads_per_xlink):
                    universe = generate_structure(
                        params=params,
                        n_chains_crosslinkers=0,
                        n_beads_per_xlink=n_beads_per_xlink,
                        n_chains_1=10,
                        n_beads_per_chain_1=5,
                        seed=1,
                        **target,
                    )
                    self.assertEqual(universe.get_nr_of_atoms(), 50)

    def test_is_active_network_rejects_invalid_config(self) -> None:
        params = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)
        with self.assertRaises(ValueError):
            is_active_network(
                params=params,
                target_p=1.5,
                n_chains_crosslinkers=10,
                n_beads_per_chain_1=5,
            )

    def test_generate_api_config_and_kwargs_handling(self) -> None:
        params = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)
        cfg = NetworkGenerationConfig(
            target_p=0.8,
            n_chains_crosslinkers=10,
            target_f=4,
            n_chains_1=20,
            n_beads_per_chain_1=8,
            seed=1,
        )
        universe = generate_structure(params=params, config=cfg)
        self.assertEqual(universe.get_nr_of_atoms(), 20 * 8 + 10)

        with self.assertRaises(TypeError):
            prepare_structure_generation(params=params, config=cfg, target_p=0.5)
        with self.assertRaises(TypeError):
            generate_structure(params=params, config=cfg, seed=2)
        with self.assertRaises(TypeError):
            is_active_network(params=params, config=cfg, seed=2)
        with self.assertRaises(TypeError):
            prepare_structure_generation(params=params, unknown_option=123)

    def test_generate_network_cli_bad_inputs(self) -> None:
        runner = CliRunner()
        with tempfile.TemporaryDirectory() as tmpdir:
            out_file = os.path.join(tmpdir, "network.dat")
            missing_parent_file = os.path.join(tmpdir, "does_not_exist", "network.dat")

            base_args = [
                "--polymer-name",
                "PDMS",
                "--target-p",
                "0.8",
                "--n-chains-crosslinkers",
                "10",
                "--n-chains-1",
                "20",
                "--n-beads-per-chain-1",
                "10",
                "--target-file",
                out_file,
            ]

            cases: list[list[str]] = [
                # Both target_p and target_wsol
                base_args + ["--target-wsol", "0.2"],
                # Missing/zero bead counts
                [
                    "--target-p",
                    "0.8",
                    "--n-chains-crosslinkers",
                    "10",
                    "--n-chains-1",
                    "20",
                    "--target-file",
                    out_file,
                ],
                # Negative counts
                base_args + ["--n-chains-1", "-5"],
                base_args + ["--n-chains-crosslinkers", "-1"],
                # Zero crosslinkers with linking requested
                base_args + ["--n-chains-crosslinkers", "0"],
                # Out-of-range / NaN target_p and target_wsol
                [
                    "--target-p",
                    "1.5",
                    "--n-chains-crosslinkers",
                    "10",
                    "--n-chains-1",
                    "20",
                    "--n-beads-per-chain-1",
                    "10",
                    "--target-file",
                    out_file,
                ],
                [
                    "--target-p",
                    "-0.1",
                    "--n-chains-crosslinkers",
                    "10",
                    "--n-chains-1",
                    "20",
                    "--n-beads-per-chain-1",
                    "10",
                    "--target-file",
                    out_file,
                ],
                [
                    "--target-p",
                    "nan",
                    "--n-chains-crosslinkers",
                    "10",
                    "--n-chains-1",
                    "20",
                    "--n-beads-per-chain-1",
                    "10",
                    "--target-file",
                    out_file,
                ],
                [
                    "--target-wsol",
                    "1.5",
                    "--n-chains-crosslinkers",
                    "10",
                    "--n-chains-1",
                    "20",
                    "--n-beads-per-chain-1",
                    "10",
                    "--target-file",
                    out_file,
                ],
                # Invalid target_f
                base_args + ["--target-f", "0"],
                # Bad seeds
                base_args + ["--seed", "-1"],
                base_args + ["--seed", str(2**32)],
                # Directory passed as --target-file
                [
                    "--target-p",
                    "0.8",
                    "--n-chains-crosslinkers",
                    "10",
                    "--n-chains-1",
                    "20",
                    "--n-beads-per-chain-1",
                    "10",
                    "--target-file",
                    tmpdir,
                ],
                # Nonexistent output parent dir
                [
                    "--target-p",
                    "0.8",
                    "--n-chains-crosslinkers",
                    "10",
                    "--n-chains-1",
                    "20",
                    "--n-beads-per-chain-1",
                    "10",
                    "--target-file",
                    missing_parent_file,
                ],
            ]

            for args in cases:
                with self.subTest(args=args):
                    res = runner.invoke(generate_network_cli, args)
                    self._assert_clean_cli_error(res)

    def test_analyse_networks_cli_bad_inputs(self) -> None:
        runner = CliRunner()
        with tempfile.TemporaryDirectory() as tmpdir:
            res_dir = runner.invoke(analyse_networks_cli, [tmpdir])
            self._assert_clean_cli_error(res_dir)

            bad_file = os.path.join(tmpdir, "malformed.dat")
            with open(bad_file, "w", encoding="utf-8") as handle:
                handle.write("not a valid LAMMPS data file\n")
            res_bad = runner.invoke(analyse_networks_cli, [bad_file])
            self._assert_clean_cli_error(res_bad)

    def test_basic_lammps_structure_stats_cli_edge_cases(self) -> None:
        runner = CliRunner()
        with tempfile.TemporaryDirectory() as tmpdir:
            res_dir = runner.invoke(basic_stats_cli, [tmpdir])
            self._assert_clean_cli_error(res_dir)

            bad_file = os.path.join(tmpdir, "malformed.dat")
            with open(bad_file, "w", encoding="utf-8") as handle:
                handle.write("not a valid LAMMPS data file\n")
            res_bad = runner.invoke(basic_stats_cli, [bad_file])
            self._assert_clean_cli_error(res_bad)

            unbonded_file = os.path.join(tmpdir, "unbonded.dat")
            with open(unbonded_file, "w", encoding="utf-8") as handle:
                handle.write(
                    "LAMMPS data file\n\n"
                    "2 atoms\n"
                    "2 atom types\n\n"
                    "0.0 10.0 xlo xhi\n"
                    "0.0 10.0 ylo yhi\n"
                    "0.0 10.0 zlo zhi\n\n"
                    "Masses\n\n"
                    "1 1.0\n"
                    "2 1.0\n\n"
                    "Atoms # angle\n\n"
                    "1 1 1 0.0 0.0 0.0 0 0 0\n"
                    "2 2 1 1.0 1.0 1.0 0 0 0\n"
                )
            res_unbonded = runner.invoke(basic_stats_cli, [unbonded_file])
            self.assertEqual(res_unbonded.exit_code, 0, msg=res_unbonded.output)
            self.assertNotIn("Traceback", res_unbonded.output)
            self.assertIn("Mean bond length: n/a", res_unbonded.output)
            self.assertIn("Mean end to end distance: n/a", res_unbonded.output)

    def test_displace_randomly_cli_bad_inputs(self) -> None:
        runner = CliRunner()
        with tempfile.TemporaryDirectory() as tmpdir:
            res_dir = runner.invoke(displace_randomly_cli, [tmpdir])
            self._assert_clean_cli_error(res_dir)

            bad_file = os.path.join(tmpdir, "malformed.dat")
            with open(bad_file, "w", encoding="utf-8") as handle:
                handle.write("not a valid LAMMPS data file\n")
            res_bad = runner.invoke(displace_randomly_cli, [bad_file])
            self._assert_clean_cli_error(res_bad)

            valid_file = os.path.join(tmpdir, "valid.dat")
            with open(valid_file, "w", encoding="utf-8") as handle:
                handle.write(
                    "LAMMPS data file\n\n"
                    "1 atoms\n"
                    "1 atom types\n\n"
                    "0.0 10.0 xlo xhi\n"
                    "0.0 10.0 ylo yhi\n"
                    "0.0 10.0 zlo zhi\n\n"
                    "Masses\n\n"
                    "1 1.0\n\n"
                    "Atoms # angle\n\n"
                    "1 1 1 0.0 0.0 0.0 0 0 0\n"
                )
            for bad_disp in ("-1.0", "nan", "inf"):
                with self.subTest(max_displacement=bad_disp):
                    res_disp = runner.invoke(
                        displace_randomly_cli, [valid_file, "--", bad_disp]
                    )
                    self._assert_clean_cli_error(res_disp)


if __name__ == "__main__":
    unittest.main()
