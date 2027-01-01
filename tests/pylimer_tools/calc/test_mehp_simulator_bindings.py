import copy
import gc
import math
import os
import pickle
import sys
import tempfile

import numpy as np

from pylimer_tools_cpp import (
    Axis,
    Box,
    ComputedDoubleValues,
    ComputedIntValues,
    CrosslinkerUniverse,
    EntanglementFilteringMode,
    EntanglementMode,
    ExitReason,
    HookeanForceEvaluator,
    LinearSystemMEHPSolver,
    LinkSwappingMode,
    MCUniverseGenerator,
    MEHPForceEvaluator,
    NonConvergenceBehaviour,
    MEHPLinearSolverConfig,
    MEHPNetwork,
    MEHPNonlinearSolverConfig,
    MEHPSimulator,
    MEHPSlipLinkSolverConfig,
    MEHPSolveResult,
    MEHPSolver,
    NonlinearSolverAlgorithm,
    NonGaussianSpringForceEvaluator,
    NonlinearOptimizationSolver,
    OutputConfiguration,
    SLESolver,
    SlipLinkRelaxationSolver,
    SlipMode,
    StrandPairEntanglements,
    StructureSimplificationMode,
    inverse_langevin,
    peel_topological_leaves,
    randomly_sample_entanglements,
    randomly_sample_entanglements_on_demand,
)

if __name__ == "__main__":
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../../"))

from tests.pylimer_tools.universe_using_test_case import UniverseUsingTestCase


class TestMEHPSimulatorBindings(UniverseUsingTestCase):
    def test_enums_and_simulator_instantiations(self) -> None:
        """Test unified enums, stateless evaluators, and MEHPSimulator constructors."""
        self.assertNotEqual(EntanglementMode.NONE, EntanglementMode.MERGED_LINKS)
        self.assertNotEqual(EntanglementMode.MERGED_LINKS, EntanglementMode.SPRING)
        self.assertNotEqual(SlipMode.FIXED, SlipMode.SLIDING)
        self.assertNotEqual(
            NonlinearSolverAlgorithm.LD_MMA, NonlinearSolverAlgorithm.LD_LBFGS
        )

        sim = MEHPSimulator(self.universe)
        gaussian_eval = HookeanForceEvaluator(1.0)
        self.assertIsInstance(gaussian_eval, HookeanForceEvaluator)
        self.assertIsInstance(gaussian_eval, MEHPForceEvaluator)
        self.assertTrue(gaussian_eval.is_linear())
        self.assertAlmostEqual(gaussian_eval.get_kappa(), 1.0)
        sim.set_force_evaluator(gaussian_eval)
        self.assertAlmostEqual(sim.get_force_evaluator().get_kappa(), 1.0)

        non_gaussian_eval = NonGaussianSpringForceEvaluator(1.0, 0.98)
        self.assertIsInstance(non_gaussian_eval, MEHPForceEvaluator)
        self.assertFalse(non_gaussian_eval.is_linear())
        self.assertAlmostEqual(non_gaussian_eval.get_kappa(), 1.0)
        self.assertAlmostEqual(non_gaussian_eval.l, 0.98)

        net = MEHPNetwork.from_universe(self.universe)
        sim_net = MEHPSimulator(net, non_gaussian_eval, is_2d=False)
        self.assertEqual(sim_net.get_nr_of_iterations(), 0)
        self.assertFalse(sim_net.get_simulation_has_run())
        self.assertEqual(sim_net.get_exit_reason(), ExitReason.UNSET)

        cu = self.universe.to_crosslinker_universe(2)
        sim_cu = MEHPSimulator(self.universe.get_box(), cu)
        self.assertEqual(sim_cu.get_nr_of_nodes(), 4)
        self.assertEqual(sim_cu.get_nr_of_strands(), 3)
        self.assertEqual(sim.get_nr_of_nodes(), 2)

        sim_rand = MEHPSimulator.construct_with_random_entanglements(
            self.saturated_universe,
            nr_of_entanglements_to_sample=3,
            upper_sampling_cutoff=3.0,
            seed="rand_ctor_seed",
            entanglement_mode=EntanglementMode.MERGED_LINKS,
        )
        self.assertGreater(sim_rand.get_nr_of_springs(), 0)

    def test_mehp_network_builders_and_properties(self) -> None:
        """Test MEHPNetwork factory methods and exposed topology properties."""
        ents = randomly_sample_entanglements(
            self.saturated_universe,
            nr_of_samples=2,
            upper_cutoff=4.0,
            seed="net_ent_seed",
            crosslinker_type=2,
            filtering_mode=EntanglementFilteringMode.NONE,
        )
        net_none = MEHPNetwork.from_universe(
            self.saturated_universe,
            ents,
            crosslinker_type=2,
            entanglement_mode=EntanglementMode.NONE,
        )
        net_merged = MEHPNetwork.from_universe(
            self.saturated_universe,
            ents,
            crosslinker_type=2,
            entanglement_mode=EntanglementMode.MERGED_LINKS,
        )
        net_spring = MEHPNetwork.from_universe(
            self.saturated_universe,
            ents,
            crosslinker_type=2,
            entanglement_mode=EntanglementMode.SPRING,
        )
        net_rand = MEHPNetwork.from_universe_with_random_entanglements(
            self.saturated_universe,
            nr_of_entanglements_to_sample=2,
            upper_sampling_cutoff=4.0,
            seed="net_rand_seed",
            entanglement_mode=EntanglementMode.MERGED_LINKS,
        )

        for net in (net_none, net_merged, net_spring, net_rand):
            net.validate()
            self.assertEqual(len(net.L), 3)
            self.assertEqual(len(net.box_halfs), 3)
            self.assertGreater(net.vol, 0.0)
            self.assertEqual(len(net.coordinates), 3 * net.nr_of_links)
            self.assertEqual(len(net.spring_contour_length), net.nr_of_springs)
            self.assertEqual(len(net.strand_contour_length), net.nr_of_strands)
            self.assertEqual(len(net.spring_partitions), net.nr_of_springs)
            self.assertEqual(len(net.spring_index_a), net.nr_of_springs)
            self.assertEqual(len(net.spring_index_b), net.nr_of_springs)
            self.assertEqual(len(net.spring_box_offset), 3 * net.nr_of_springs)
            self.assertEqual(len(net.strand_index_of_spring), net.nr_of_springs)
            self.assertEqual(len(net.link_is_entanglement), net.nr_of_links)
            self.assertEqual(len(net.spring_is_entanglement), net.nr_of_springs)
            self.assertEqual(len(net.old_atom_ids), net.nr_of_links)
            self.assertEqual(len(net.old_atom_types), net.nr_of_links)
            self.assertIsInstance(net.assume_box_large_enough, bool)
            self.assertIsInstance(net.assume_complete, bool)
            self.assertFalse(hasattr(net, "remove_primary_loops"))
            self.assertGreaterEqual(net.mean_spring_contour_length, 0.0)
            self.assertGreaterEqual(net.mean_strand_contour_length, 0.0)
            self.assertGreaterEqual(net.default_bond_length, 0.0)
            self.assertGreater(net.default_r02, 0.0)

        with self.assertRaises(AttributeError):
            net_none.L = [1.0, 1.0, 1.0]  # type: ignore[misc]
        with self.assertRaises(AttributeError):
            net_none.box_halfs = [0.5, 0.5, 0.5]  # type: ignore[misc]
        with self.assertRaises(AttributeError):
            net_none.vol = 1.0  # type: ignore[misc]
        u_zero = np.zeros(3 * net_none.nr_of_links)
        self.assertEqual(
            len(net_none.find_active_strands_in_dir(u_zero, Axis.X)),
            net_none.nr_of_strands,
        )
        self.assertEqual(
            len(net_none.get_gamma_factors_in_dir(u_zero, Axis.X, 1.0)),
            net_none.nr_of_springs,
        )
        if net_none.nr_of_links > 0:
            self.assertIsInstance(net_none.get_spring_indices_of_link(0), list)

        self.assertEqual(net_none.nr_of_links, net_none.nr_of_nodes)
        self.assertFalse(np.any(net_none.link_is_entanglement))
        self.assertFalse(np.any(net_none.spring_is_entanglement))
        if len(ents.pairs_of_atoms) > 0:
            self.assertGreater(net_merged.nr_of_links, net_merged.nr_of_nodes)
            self.assertTrue(np.any(net_merged.link_is_entanglement))
            self.assertFalse(np.any(net_merged.spring_is_entanglement))
            self.assertTrue(np.any(net_spring.spring_is_entanglement))

    def test_inverse_langevin_symmetry(self) -> None:
        """Test langevin_inv symmetry: langevin_inv(-x) == -langevin_inv(x)."""
        test_values = [0.0, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.999, 1.5]
        for val in test_values:
            pos = inverse_langevin(val)
            neg = inverse_langevin(-val)
            self.assertAlmostEqual(neg, -pos, places=7)
            if val > 0:
                self.assertGreater(pos, 0.0)
                self.assertLess(neg, 0.0)

    def test_box_is_valid_offset_negative(self) -> None:
        """Test Box::isValidOffset with negative offsets."""
        box = Box(10.0, 10.0, 10.0)
        # Periodic offset of -1 box length in x should be valid
        valid_offset = np.array([-10.0, 0.0, 0.0])
        self.assertTrue(box.is_valid_offset(valid_offset))

        # Offset of -1.5 box lengths in x should be invalid
        invalid_offset = np.array([-15.0, 0.0, 0.0])
        self.assertFalse(box.is_valid_offset(invalid_offset))

        # Mixed signs
        mixed_valid = np.array([-20.0, 10.0, -30.0])
        self.assertTrue(box.is_valid_offset(mixed_valid))

    def test_keep_alive_evaluator_lifetime(self) -> None:
        """Test shared_ptr lifetime keeps evaluator alive with MEHPSimulator."""

        def create_sim_from_network() -> MEHPSimulator:
            net = MEHPNetwork.from_universe(self.universe)
            evaluator = HookeanForceEvaluator(2.5)
            return MEHPSimulator(net, evaluator, is_2d=False)

        def create_sim_via_setter() -> MEHPSimulator:
            sim = MEHPSimulator(self.universe)
            sim.set_force_evaluator(HookeanForceEvaluator(2.5))
            return sim

        for builder in (create_sim_from_network, create_sim_via_setter):
            sim = builder()
            gc.collect()
            sim.run()
            self.assertTrue(sim.get_simulation_has_run())
            self.assertGreater(sim.get_nr_of_iterations(), 0)

    def test_non_gaussian_stress_contribution_at_zero(self) -> None:
        """Test stress contribution at r=0 returns 0.0 without NaN and validates contour_length."""
        evaluator = NonGaussianSpringForceEvaluator(1.0, 1.0)
        self.assertEqual(evaluator.l, 1.0)
        stress = evaluator.evaluate_stress_contribution([0.0, 0.0, 0.0], 0, 0, 10.0)
        self.assertEqual(stress, 0.0)
        self.assertFalse(math.isnan(stress))
        with self.assertRaises(ValueError):
            evaluator.evaluate_stress_contribution([0.0, 0.0, 0.0], 0, 0, 0.0)

    def test_metal_cg_force_balance_relaxation(self) -> None:
        """Test that MEHPSimulator with METAL_CG completes force relaxation."""
        try:
            sim = MEHPSimulator(self.small_universe)
            cfg = MEHPLinearSolverConfig()
            cfg.solver = SLESolver.METAL_CG
            sim.run(cfg)
            self.assertGreater(sim.get_nr_of_iterations(), 0)
        except RuntimeError as e:
            if "Metal acceleration is not enabled" in str(
                e
            ) or "Metal GPU backend is not available" in str(e):
                self.skipTest(f"Metal not available: {e}")
            else:
                raise

    def test_auto_sle_solver_relaxation(self) -> None:
        """Test that MEHPSimulator with SLESolver.AUTO completes and rejects strings."""
        sim1 = MEHPSimulator(self.small_universe)
        cfg1 = MEHPLinearSolverConfig()
        cfg1.solver = SLESolver.AUTO
        res1 = sim1.run(cfg1)
        self.assertIsInstance(res1, MEHPSolveResult)
        self.assertGreater(res1.nr_of_iterations, 0)
        self.assertGreater(sim1.get_nr_of_iterations(), 0)

        cfg2 = MEHPLinearSolverConfig()
        with self.assertRaises(TypeError):
            cfg2.solver = "auto"  # type: ignore[assignment]
        with self.assertRaises(TypeError):
            cfg2.solver = "default"  # type: ignore[assignment]

    def test_solver_configs_and_simulator_methods(self) -> None:
        """Test all three solver configs, solver instances, and simulator observables."""
        linear_solver = LinearSystemMEHPSolver()
        slip_solver = SlipLinkRelaxationSolver()
        nonlinear_solver = NonlinearOptimizationSolver()
        self.assertIsInstance(linear_solver, MEHPSolver)
        self.assertIsInstance(slip_solver, MEHPSolver)
        self.assertIsInstance(nonlinear_solver, MEHPSolver)

        linear_cfg = MEHPLinearSolverConfig()
        self.assertEqual(linear_cfg.cg_fallback_max_iterations, 20000)
        linear_cfg.cg_fallback_max_iterations = 10000
        self.assertEqual(linear_cfg.cg_fallback_max_iterations, 10000)
        linear_cfg.in_place_rebuild_threshold = 0.25
        self.assertAlmostEqual(linear_cfg.in_place_rebuild_threshold, 0.25)
        linear_cfg.residual_reduction = 1e-12
        linear_cfg.max_iterations = 10000
        linear_cfg.gradient_descent_learning_rate = 0.01
        linear_cfg.slip_mode = SlipMode.FIXED

        gen = MCUniverseGenerator(20.0, 20.0, 20.0)
        gen.set_seed(321)
        gen.set_mean_squared_bead_distance(1.0)
        gen.config_nr_of_mc_steps(0)
        gen.add_crosslinkers(40, 4, 2)
        gen.add_strands(75, [25] * 75, 1)
        gen.link_strands_to_conversion(0.9)
        sim = MEHPSimulator(gen.get_universe())
        sim.config_mean_bond_length(1.0)
        self.assertAlmostEqual(sim.get_default_bond_length(), 1.0)
        sim.config_mean_squared_bond_length(1.44)
        self.assertAlmostEqual(sim.get_default_r0_square(), 1.44)
        sim.config_assume_box_large_enough(False)
        sim.config_assume_network_is_complete(False)
        self.assertFalse(hasattr(sim, "config_remove_primary_loops"))
        self.assertFalse(sim.get_is_2d())

        sim.deform_to(Box(22.0, 20.0, 20.0))
        self.assertAlmostEqual(sim.get_volume(), 8800.0)

        res = sim.run(LinearSystemMEHPSolver(linear_cfg))
        self.assertEqual(sim.get_last_solve_result().exit_reason, res.exit_reason)
        self.assertEqual(sim.get_exit_reason(), res.exit_reason)
        self.assertTrue(sim.get_simulation_has_run())
        self.assertGreater(sim.get_nr_of_links(), 0)
        self.assertGreater(sim.get_nr_of_nodes(), 0)
        self.assertGreater(sim.get_nr_of_strands(), 0)
        self.assertGreater(sim.get_nr_of_springs(), 0)
        self.assertGreaterEqual(sim.get_nr_of_active_nodes(), 0)
        self.assertGreaterEqual(sim.get_nr_of_active_springs(), 0)
        self.assertGreaterEqual(sim.get_nr_of_active_strands(), 0)
        self.assertGreater(sim.get_energy(), 0.0)
        self.assertEqual(len(sim.get_residuals()), 3 * sim.get_nr_of_links())
        self.assertLess(sim.get_residual_norm(), 1e-6)
        self.assertEqual(sim.get_stress_tensor().shape, (3, 3))
        self.assertAlmostEqual(
            sim.get_pressure(), float(np.trace(sim.get_stress_tensor()) / 3.0)
        )
        self.assertGreater(sim.get_gamma(), 0.0)
        self.assertGreater(sim.get_gamma_factor(), 0.0)
        self.assertEqual(len(sim.get_gamma_factors()), sim.get_nr_of_springs())
        self.assertEqual(
            len(sim.get_gamma_factors_in_dir(Axis.X)), sim.get_nr_of_springs()
        )
        self.assertEqual(len(sim.get_coordinates()), 3 * sim.get_nr_of_links())
        self.assertEqual(len(sim.get_spring_vectors()), 3 * sim.get_nr_of_springs())
        self.assertEqual(len(sim.get_spring_lengths()), sim.get_nr_of_springs())
        self.assertGreater(sim.get_average_spring_length(), 0.0)
        self.assertEqual(len(sim.get_spring_contour_length()), sim.get_nr_of_springs())
        self.assertEqual(len(sim.get_spring_partitions()), sim.get_nr_of_springs())
        self.assertEqual(len(sim.get_strand_contour_length()), sim.get_nr_of_strands())
        self.assertGreater(sim.get_average_contour_length(), 0.0)
        self.assertIsInstance(sim.get_effective_functionality_of_atoms(), dict)
        self.assertGreaterEqual(sim.count_active_clustered_atoms(), 0.0)
        self.assertIsInstance(sim.get_indices_of_active_nodes(), list)
        self.assertGreaterEqual(sim.get_num_intra_chain_slip_links(), 0)
        xv = sim.get_crosslinker_verse()
        self.assertEqual(xv.get_nr_of_atoms(), sim.get_nr_of_nodes())

        disps = np.array(sim.get_current_displacements(), copy=True)
        sim.set_current_displacements(disps)
        np.testing.assert_allclose(sim.get_current_displacements(), disps)

        # Test 2D toggle zeros z-components
        sim_2d = MEHPSimulator(self.saturated_universe)
        sim_2d.set_is_2d(True)
        self.assertTrue(sim_2d.get_is_2d())
        sim_2d.run()
        self.assertEqual(sim_2d.get_stress_tensor()[2, 2], 0.0)

        # Test dynamic slip-link insertion on simulator
        sim_sl = MEHPSimulator(self.saturated_universe)
        added = sim_sl.randomly_add_slip_links(2, cutoff=4.0, seed="add_sl_seed")
        self.assertGreaterEqual(added, 0)
        sim_sl.validate_network()

    def test_solver_precondition_value_errors(self) -> None:
        """Test that violated solver preconditions raise ValueError."""
        non_gaussian_eval = NonGaussianSpringForceEvaluator(1.0, 1.0)
        sim_ng = MEHPSimulator(
            MEHPNetwork.from_universe(self.universe), non_gaussian_eval
        )

        # LinearSystemMEHPSolver rejects nonlinear evaluator
        with self.assertRaises(ValueError):
            sim_ng.run(MEHPLinearSolverConfig())

        # SlipLinkRelaxationSolver rejects nonlinear evaluator
        with self.assertRaises(ValueError):
            sim_ng.run(MEHPSlipLinkSolverConfig())

        # LinearSystemMEHPSolver rejects SlipMode.SLIDING
        sim_hookean = MEHPSimulator(self.universe)
        lin_sliding = MEHPLinearSolverConfig()
        lin_sliding.slip_mode = SlipMode.SLIDING
        with self.assertRaises(ValueError):
            sim_hookean.run(lin_sliding)

        # LinearSystemMEHPSolver rejects deprecated X1F_X2F_THEN_INACTIVE and invalid max_iterations
        lin_bad_simp = MEHPLinearSolverConfig()
        lin_bad_simp.simplification_mode = (
            StructureSimplificationMode.X1F_X2F_THEN_INACTIVE
        )
        with self.assertRaises(ValueError):
            sim_hookean.run(lin_bad_simp)

        lin_bad_iter = MEHPLinearSolverConfig()
        lin_bad_iter.max_iterations = 0
        with self.assertRaises(ValueError):
            sim_hookean.run(lin_bad_iter)

        # NonlinearOptimizationSolver rejects SlipMode.SLIDING
        nl_sliding = MEHPNonlinearSolverConfig()
        nl_sliding.slip_mode = SlipMode.SLIDING
        with self.assertRaises(ValueError):
            sim_hookean.run(nl_sliding)

        # SlipLinkRelaxationSolver with SlipMode.SLIDING rejects SPRING-mode networks
        gen = MCUniverseGenerator(18.0, 18.0, 18.0)
        gen.set_seed(77)
        gen.add_strands(60, [20] * 60)
        gen.add_crosslinkers(30, 4)
        gen.link_strands_to_conversion(0.9)
        es = gen.sample_entanglements(
            20,
            2.5,
            0.0,
            0,
            3.0,
            "spring_err_seed",
            EntanglementFilteringMode.OMIT_INACTIVE,
        )
        if len(es) > 0:
            sim_spring = gen.get_mehp_simulator(es, EntanglementMode.SPRING)
            sl_sliding = MEHPSlipLinkSolverConfig()
            sl_sliding.slip_mode = SlipMode.SLIDING
            with self.assertRaises(ValueError):
                sim_spring.run(sl_sliding)

    def test_cross_method_parity(self) -> None:
        """Verify Linear, Fixed SlipLink, and Nonlinear solvers agree on Hookean networks."""
        gen = MCUniverseGenerator(20.0, 20.0, 20.0)
        gen.set_seed(999)
        gen.set_mean_squared_bead_distance(1.0)
        gen.config_nr_of_mc_steps(0)
        gen.add_crosslinkers(40, 4, 2)
        gen.add_strands(75, [25] * 75, 1)
        gen.link_strands_to_conversion(0.9)

        es = gen.sample_entanglements(
            25,
            2.5,
            0.0,
            0,
            3.0,
            "parity_seed",
            filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
        )
        base_net = gen.get_mehp_network(
            es,
            EntanglementMode.MERGED_LINKS,
            remove_dangling_chains=False,
            include_free_chains=True,
        )
        with self.assertRaises(TypeError):
            gen.get_mehp_network(crosslinker_type=2)  # type: ignore[call-arg]
        deformed_box = Box(22.0, 19.0, 19.5)

        sim_linear = MEHPSimulator(base_net, HookeanForceEvaluator(1.0), is_2d=False)
        sim_linear.deform_to(deformed_box)
        lin_cfg = MEHPLinearSolverConfig()
        lin_cfg.residual_reduction = 1e-14
        sim_linear.run(lin_cfg)

        sim_sliplink_fixed = MEHPSimulator(
            base_net, HookeanForceEvaluator(1.0), is_2d=False
        )
        sim_sliplink_fixed.deform_to(deformed_box)
        sl_fixed_cfg = MEHPSlipLinkSolverConfig()
        sl_fixed_cfg.slip_mode = SlipMode.FIXED
        sl_fixed_cfg.xtol = 1e-12
        sl_fixed_cfg.max_nr_of_steps = 50000
        sim_sliplink_fixed.run(sl_fixed_cfg)

        sim_nonlinear = MEHPSimulator(base_net, HookeanForceEvaluator(1.0), is_2d=False)
        sim_nonlinear.deform_to(deformed_box)
        nl_cfg = MEHPNonlinearSolverConfig()
        nl_cfg.algorithm = NonlinearSolverAlgorithm.LD_LBFGS
        nl_cfg.xtol = 1e-12
        nl_cfg.ftol = 1e-14
        nl_cfg.max_nr_of_steps = 50000
        sim_nonlinear.run(nl_cfg)

        for sim_other in (sim_sliplink_fixed, sim_nonlinear):
            self.assertAlmostEqual(
                sim_other.get_energy(), sim_linear.get_energy(), places=4
            )
            self.assertAlmostEqual(
                sim_other.get_gamma_factor(1.0),
                sim_linear.get_gamma_factor(1.0),
                places=4,
            )
            np.testing.assert_allclose(
                sim_other.get_stress_tensor(),
                sim_linear.get_stress_tensor(),
                rtol=1e-3,
                atol=1e-5,
            )
            self.assertAlmostEqual(
                sim_other.get_active_weight_fraction(),
                sim_linear.get_active_weight_fraction(),
                places=6,
            )

        # Sliding slip-links relax further than fixed links
        sim_sliding = MEHPSimulator(base_net, HookeanForceEvaluator(1.0), is_2d=False)
        sim_sliding.deform_to(deformed_box)
        sl_sliding_cfg = MEHPSlipLinkSolverConfig()
        sl_sliding_cfg.slip_mode = SlipMode.SLIDING
        sl_sliding_cfg.xtol = 1e-10
        sl_sliding_cfg.max_nr_of_steps = 100000
        sim_sliding.run(sl_sliding_cfg)
        self.assertLessEqual(
            sim_sliding.get_energy(), sim_sliplink_fixed.get_energy() + 1e-6
        )

    def test_non_gaussian_with_entanglement_links(self) -> None:
        """Test NonGaussianSpringForceEvaluator combined with EntanglementMode.MERGED_LINKS."""
        gen = MCUniverseGenerator(20.0, 20.0, 20.0)
        gen.set_seed(321)
        gen.set_mean_squared_bead_distance(1.0)
        gen.config_nr_of_mc_steps(0)
        gen.add_crosslinkers(35, 4, 2)
        gen.add_strands(65, [25] * 65, 1)
        gen.link_strands_to_conversion(0.9)

        es = gen.sample_entanglements(
            20,
            2.5,
            0.0,
            0,
            3.0,
            "ng_ent_seed",
            filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
        )
        net = gen.get_mehp_network(es, EntanglementMode.MERGED_LINKS)
        sim = MEHPSimulator(net, NonGaussianSpringForceEvaluator(1.0, 1.0), is_2d=False)
        sim.deform_to(Box(22.0, 19.0, 19.0))

        # Auto-dispatches to NonlinearOptimizationSolver since evaluator.is_linear() is False
        res = sim.run()
        self.assertTrue(sim.get_simulation_has_run())
        self.assertIn(
            res.exit_reason,
            (ExitReason.X_TOLERANCE, ExitReason.F_TOLERANCE, ExitReason.MAX_STEPS),
        )
        self.assertGreater(sim.get_energy(), 0.0)
        self.assertGreater(sim.get_gamma_factor(1.0), 0.0)
        stress = sim.get_stress_tensor()
        self.assertTrue(np.all(np.isfinite(stress)))
        np.testing.assert_allclose(stress, stress.T, atol=1e-10)

    def test_universe_free_force_balance(self) -> None:
        """Test Universe-free on-demand entanglement sampling and unified MEHPSimulator."""
        gen = MCUniverseGenerator(22.0, 22.0, 22.0)
        # equal active fractions of both entanglement modes, asserted below, do
        # not hold for every network
        gen.set_seed(1)
        gen.set_mean_squared_bead_distance(1.0)
        gen.config_nr_of_mc_steps(0)

        gen.add_crosslinkers(60, 4, 2)
        gen.add_strands(110, [25] * 110, 1)
        gen.add_monofunctional_strands(10, [15] * 10, 4)
        gen.link_strands_to_conversion(0.88)

        cu = gen.get_crosslinker_universe()
        self.assertIsInstance(cu, CrosslinkerUniverse)
        self.assertEqual(len(cu.xlink_x), 60)
        self.assertEqual(len(cu.beads_in_strand), 120)

        box = gen.get_box()
        self.assertAlmostEqual(box.get_lx(), 22.0)

        es_direct = randomly_sample_entanglements_on_demand(
            cu,
            box,
            nr_of_samples=40,
            upper_cutoff=2.5,
            lower_cutoff=0.2,
            minimum_nr_of_samples=10,
            same_strand_cutoff=3.0,
            seed="py_seed_42",
            filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
        )
        self.assertIsInstance(es_direct, StrandPairEntanglements)
        self.assertGreaterEqual(len(es_direct), 10)
        self.assertLessEqual(len(es_direct), 40)

        es_gen = gen.sample_entanglements(
            nr_of_entanglements_to_sample=40,
            upper_cutoff=2.5,
            lower_cutoff=0.2,
            minimum_nr_of_entanglements=10,
            same_strand_cutoff=3.0,
            seed="py_seed_42",
            filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
        )
        self.assertEqual(len(es_gen), len(es_direct))
        self.assertEqual(es_gen.strand_idx_1, es_direct.strand_idx_1)
        self.assertEqual(es_gen.strand_idx_2, es_direct.strand_idx_2)

        # Sliding slip-link simulator without Universe
        sim_slip = gen.get_mehp_simulator(
            es_gen, entanglement_mode=EntanglementMode.MERGED_LINKS
        )
        sim_slip.validate_network()
        slip_cfg = MEHPSlipLinkSolverConfig()
        slip_cfg.slip_mode = SlipMode.SLIDING
        slip_cfg.link_swapping_mode = LinkSwappingMode.NO_SWAPPING
        sim_slip.run(slip_cfg)
        self.assertTrue(sim_slip.get_simulation_has_run())

        # Fixed merged entanglement links without Universe
        sim_merged = gen.get_mehp_simulator(
            es_gen, entanglement_mode=EntanglementMode.MERGED_LINKS
        )
        sim_merged.validate_network()
        linear_cfg = MEHPLinearSolverConfig()
        linear_cfg.simplification_mode = StructureSimplificationMode.INACTIVE_THEN_X2F
        sim_merged.run(linear_cfg)
        self.assertGreater(sim_merged.get_active_weight_fraction(), 0.0)
        self.assertGreater(sim_merged.get_soluble_weight_fraction(), 0.0)
        self.assertAlmostEqual(
            sim_merged.get_active_weight_fraction()
            + sim_merged.get_dangling_weight_fraction()
            + sim_merged.get_soluble_weight_fraction(),
            1.0,
            places=6,
        )
        self.assertGreater(sim_merged.get_gamma_factor(1.0), 0.0)

        # Entanglements as compliant springs without Universe
        sim_springs = gen.get_mehp_simulator(
            es_gen, entanglement_mode=EntanglementMode.SPRING
        )
        sim_springs.validate_network()
        self.assertEqual(
            sim_springs.get_nr_of_links() - sim_springs.get_nr_of_nodes(),
            2 * len(es_gen),
        )
        self.assertEqual(
            int(np.sum(sim_springs.get_network().spring_is_entanglement)),
            len(es_gen),
        )
        sim_springs.run(linear_cfg)
        self.assertAlmostEqual(
            sim_springs.get_soluble_weight_fraction(),
            sim_merged.get_soluble_weight_fraction(),
            places=6,
        )
        self.assertAlmostEqual(
            sim_springs.get_active_weight_fraction(),
            sim_merged.get_active_weight_fraction(),
            places=6,
        )

    def test_mehp_sampling_filtering_and_simplification_modes(self) -> None:
        """Test interaction between sampling-time topological filtering and simplification."""
        # small enough for the network to span the periodic box
        gen = MCUniverseGenerator(15.0, 15.0, 15.0)
        gen.set_seed(42)
        gen.add_strands(100, [20] * 100)
        gen.add_crosslinkers(50, 4)
        gen.link_strands_to_conversion(0.85)

        es_filt = gen.sample_entanglements(
            30,
            2.5,
            0.0,
            0,
            3.0,
            "seed_f",
            filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
        )
        es_unfilt = gen.sample_entanglements(
            30,
            2.5,
            0.0,
            0,
            3.0,
            "seed_f",
            filtering_mode=EntanglementFilteringMode.NONE,
        )
        self.assertLessEqual(len(es_filt), len(es_unfilt))

        sim_filt = gen.get_mehp_simulator(
            es_filt, entanglement_mode=EntanglementMode.MERGED_LINKS
        )
        sim_unfilt = gen.get_mehp_simulator(
            es_unfilt, entanglement_mode=EntanglementMode.MERGED_LINKS
        )

        # Unfiltered network initially contains more entanglement links from dangling chains
        self.assertGreater(
            sim_unfilt.get_nr_of_links() - sim_unfilt.get_nr_of_nodes(),
            sim_filt.get_nr_of_links() - sim_filt.get_nr_of_nodes(),
        )

        linear_cfg = MEHPLinearSolverConfig()
        linear_cfg.simplification_mode = StructureSimplificationMode.INACTIVE_THEN_X2F
        sim_filt.run(linear_cfg)
        sim_unfilt.run(linear_cfg)

        self.assertGreater(sim_filt.get_gamma_factor(1.0), 0.0)
        self.assertGreater(sim_unfilt.get_gamma_factor(1.0), 0.0)
        self.assertGreater(sim_filt.get_active_weight_fraction(), 0.0)
        self.assertGreater(sim_unfilt.get_active_weight_fraction(), 0.0)

    def test_on_demand_entanglement_sampling(self) -> None:
        """Test on-demand Brownian bridge entanglement sampling with bounding box culling."""
        gen = MCUniverseGenerator(22.0, 22.0, 22.0)
        gen.set_seed(123456)
        gen.set_mean_squared_bead_distance(1.0)
        gen.config_nr_of_mc_steps(0)

        gen.add_crosslinkers(60, 4, 2)
        gen.add_strands(110, [25] * 110, 1)
        gen.add_monofunctional_strands(10, [15] * 10, 4)
        gen.link_strands_to_conversion(0.88)

        cu = gen.get_crosslinker_universe()
        box = gen.get_box()

        es_direct = randomly_sample_entanglements_on_demand(
            cu,
            box,
            nr_of_samples=40,
            upper_cutoff=2.5,
            lower_cutoff=0.2,
            minimum_nr_of_samples=10,
            same_strand_cutoff=3.0,
            seed="od_seed_42",
            filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
        )
        self.assertIsInstance(es_direct, StrandPairEntanglements)
        self.assertGreaterEqual(len(es_direct), 10)
        self.assertLessEqual(len(es_direct), 40)

        es_unified = randomly_sample_entanglements(
            cu,
            box,
            nr_of_samples=40,
            upper_cutoff=2.5,
            lower_cutoff=0.2,
            minimum_nr_of_samples=10,
            same_strand_cutoff=3.0,
            seed="od_seed_42",
            filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
        )
        self.assertEqual(len(es_unified), len(es_direct))
        self.assertEqual(es_unified.strand_idx_1, es_direct.strand_idx_1)
        self.assertEqual(es_unified.strand_idx_2, es_direct.strand_idx_2)

        es_gen_method = gen.sample_entanglements(
            nr_of_entanglements_to_sample=40,
            upper_cutoff=2.5,
            lower_cutoff=0.2,
            minimum_nr_of_entanglements=10,
            same_strand_cutoff=3.0,
            seed="od_seed_42",
            filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
        )
        self.assertEqual(len(es_gen_method), len(es_direct))
        self.assertEqual(es_gen_method.strand_idx_1, es_direct.strand_idx_1)
        self.assertEqual(es_gen_method.strand_idx_2, es_direct.strand_idx_2)

        sim_merged = gen.get_mehp_simulator(
            es_gen_method, entanglement_mode=EntanglementMode.MERGED_LINKS
        )
        sim_merged.validate_network()
        linear_cfg = MEHPLinearSolverConfig()
        linear_cfg.simplification_mode = StructureSimplificationMode.INACTIVE_THEN_X2F
        sim_merged.run(linear_cfg)
        self.assertGreater(sim_merged.get_active_weight_fraction(), 0.0)
        self.assertGreater(sim_merged.get_gamma_factor(1.0), 0.0)

        # Sampling and building directly via MCUniverseGenerator.get_mehp_simulator
        sim_direct = gen.get_mehp_simulator(
            40,
            2.5,
            lower_cutoff=0.2,
            minimum_nr_of_entanglements=10,
            same_strand_cutoff=3.0,
            seed="od_seed_direct",
        )
        sim_direct.validate_network()
        self.assertGreater(sim_direct.get_nr_of_links(), sim_direct.get_nr_of_nodes())

    def test_universe_to_crosslinker_universe_and_leaf_peeling(self) -> None:
        """Test Universe.to_crosslinker_universe, peel_topological_leaves, identify_active_atoms."""
        u = self.universe
        cu = u.to_crosslinker_universe(2)
        self.assertIsInstance(cu, CrosslinkerUniverse)
        self.assertGreater(len(cu.xlink_types), 0)
        self.assertGreater(len(cu.beads_in_strand), 0)

        ignored_strands = u.peel_topological_leaves(2)
        self.assertEqual(len(ignored_strands), len(cu.beads_in_strand))

        active_atoms = u.identify_active_atoms(2)
        self.assertEqual(len(active_atoms), u.get_nr_of_atoms())

        # Test peel_topological_leaves free function
        ignored_free = peel_topological_leaves(cu)
        self.assertEqual(list(ignored_free), list(ignored_strands))

    def test_entanglement_filtering_modes(self) -> None:
        """Test EntanglementFilteringMode enum and discrete sampling with filtering modes."""
        self.assertEqual(int(EntanglementFilteringMode.NONE), 0)
        self.assertEqual(int(EntanglementFilteringMode.OMIT_INACTIVE), 1)
        self.assertEqual(int(EntanglementFilteringMode.PRUNE_UPFRONT), 2)

        u = self.universe
        # Sample with EntanglementFilteringMode.PRUNE_UPFRONT
        es_prune = randomly_sample_entanglements(
            u,
            nr_of_samples=2,
            upper_cutoff=4.0,
            lower_cutoff=0.0,
            minimum_nr_of_samples=0,
            same_strand_cutoff=2.0,
            seed="py_test_seed",
            crosslinker_type=2,
            ignore_crosslinks=True,
            filtering_mode=EntanglementFilteringMode.PRUNE_UPFRONT,
        )
        self.assertIsInstance(es_prune.pairs_of_atoms, list)

        # Sample with EntanglementFilteringMode.OMIT_INACTIVE
        es_omit = randomly_sample_entanglements(
            u,
            nr_of_samples=2,
            upper_cutoff=4.0,
            lower_cutoff=0.0,
            minimum_nr_of_samples=0,
            same_strand_cutoff=2.0,
            seed="py_test_seed",
            crosslinker_type=2,
            ignore_crosslinks=True,
            filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
        )
        self.assertIsInstance(es_omit.pairs_of_atoms, list)

        # Sample with EntanglementFilteringMode.NONE
        es_none = randomly_sample_entanglements(
            u,
            nr_of_samples=2,
            upper_cutoff=4.0,
            lower_cutoff=0.0,
            minimum_nr_of_samples=0,
            same_strand_cutoff=2.0,
            seed="py_test_seed",
            crosslinker_type=2,
            ignore_crosslinks=True,
            filtering_mode=EntanglementFilteringMode.NONE,
        )
        self.assertIsInstance(es_none.pairs_of_atoms, list)

        # Passing string to filtering_mode should raise TypeError
        with self.assertRaises(TypeError):
            randomly_sample_entanglements(
                u,
                nr_of_samples=2,
                upper_cutoff=4.0,
                filtering_mode="omit_inactive",  # type: ignore[arg-type]
            )
        with self.assertRaises(TypeError):
            randomly_sample_entanglements(
                u,
                nr_of_samples=2,
                upper_cutoff=4.0,
                filtering_mode=True,  # type: ignore[arg-type]
            )

    def test_cereal_serialization_and_pickle(self) -> None:
        """Test Cereal string/file serialization and pickle round-tripping."""
        net = MEHPNetwork.from_universe(self.saturated_universe)
        sim = MEHPSimulator(net, NonGaussianSpringForceEvaluator(1.5, 0.9), is_2d=False)
        sim.deform_to(Box(11.0, 10.0, 10.0))
        sim.run()

        if hasattr(sim, "serialize_to_string"):
            serialized = sim.serialize_to_string()
            self.assertIsInstance(serialized, bytes)
            self.assertGreater(len(serialized), 0)
            restored_str = MEHPSimulator.construct_from_string(serialized)
            self.assertEqual(restored_str.get_nr_of_links(), sim.get_nr_of_links())
            self.assertEqual(restored_str.get_nr_of_springs(), sim.get_nr_of_springs())
            self.assertEqual(
                restored_str.get_nr_of_iterations(), sim.get_nr_of_iterations()
            )
            self.assertTrue(restored_str.get_simulation_has_run())
            self.assertAlmostEqual(
                restored_str.get_energy(), sim.get_energy(), places=10
            )
            self.assertAlmostEqual(
                restored_str.get_gamma_factor(), sim.get_gamma_factor(), places=10
            )
            self.assertAlmostEqual(
                restored_str.get_force_evaluator().get_kappa(), 1.5, places=10
            )
            np.testing.assert_allclose(
                restored_str.get_current_displacements(),
                sim.get_current_displacements(),
            )

        if hasattr(sim, "write_restart_file"):
            with tempfile.TemporaryDirectory() as tmpdir:
                restart_path = os.path.join(tmpdir, "mehp_restart.cereal")
                sim.write_restart_file(restart_path)
                restored_file = MEHPSimulator.read_restart_file(restart_path)
                self.assertEqual(restored_file.get_nr_of_links(), sim.get_nr_of_links())
                self.assertAlmostEqual(
                    restored_file.get_energy(), sim.get_energy(), places=10
                )

        if hasattr(MEHPSimulator, "__getstate__"):
            restored_pkl = pickle.loads(pickle.dumps(sim))
            self.assertEqual(restored_pkl.get_nr_of_links(), sim.get_nr_of_links())
            self.assertEqual(restored_pkl.get_nr_of_springs(), sim.get_nr_of_springs())
            self.assertAlmostEqual(
                restored_pkl.get_energy(), sim.get_energy(), places=10
            )
            self.assertAlmostEqual(
                restored_pkl.get_gamma_factor(), sim.get_gamma_factor(), places=10
            )
            np.testing.assert_allclose(
                restored_pkl.get_current_displacements(),
                sim.get_current_displacements(),
            )

    def test_force_evaluator_pickle_kappa_and_langevin_continuity(self) -> None:
        """Test pickling of built-in evaluators, kappa scaling, C1 continuity, and NaN checks."""
        hookean = HookeanForceEvaluator(2.5)
        hookean_rt = pickle.loads(pickle.dumps(hookean))
        self.assertIsInstance(hookean_rt, HookeanForceEvaluator)
        self.assertAlmostEqual(hookean_rt.get_kappa(), 2.5)

        ng_zero = NonGaussianSpringForceEvaluator(0.0, 1.7)
        ng_unit = NonGaussianSpringForceEvaluator(1.0, 1.7)
        ng_scaled = NonGaussianSpringForceEvaluator(2.5, 1.7)
        ng_rt = pickle.loads(pickle.dumps(ng_scaled))
        self.assertIsInstance(ng_rt, NonGaussianSpringForceEvaluator)
        self.assertAlmostEqual(ng_rt.get_kappa(), 2.5)
        self.assertAlmostEqual(ng_rt.get_segment_length(), 1.7)
        self.assertAlmostEqual(ng_rt.l, 1.7)

        vec = np.array([1.2, -0.7, 0.4])
        n_c = 5.0
        self.assertEqual(ng_zero.evaluate_spring_energy(vec, n_c), 0.0)
        np.testing.assert_allclose(
            ng_zero.evaluate_spring_force(vec, n_c), np.zeros(3), atol=1e-15
        )
        np.testing.assert_allclose(
            ng_zero.evaluate_spring_stiffness(vec, n_c), np.zeros((3, 3)), atol=1e-15
        )

        self.assertAlmostEqual(
            ng_rt.evaluate_spring_energy(vec, n_c),
            2.5 * ng_unit.evaluate_spring_energy(vec, n_c),
            places=12,
        )
        np.testing.assert_allclose(
            ng_rt.evaluate_spring_force(vec, n_c),
            2.5 * ng_unit.evaluate_spring_force(vec, n_c),
            rtol=1e-12,
        )
        np.testing.assert_allclose(
            ng_rt.evaluate_spring_stiffness(vec, n_c),
            2.5 * ng_unit.evaluate_spring_stiffness(vec, n_c),
            rtol=1e-12,
        )

        # C1 continuity of inverse_langevin at x_c = 0.99999
        x_c = 0.99999
        val_c = inverse_langevin(x_c)
        h = 1e-9
        slope_left = (val_c - inverse_langevin(x_c - h)) / h
        slope_right = (inverse_langevin(x_c + h) - val_c) / h
        self.assertAlmostEqual(inverse_langevin(x_c - 1e-8), val_c, delta=val_c * 5e-3)
        self.assertAlmostEqual(inverse_langevin(x_c + 1e-8), val_c, delta=val_c * 5e-3)
        self.assertAlmostEqual(slope_right, slope_left, delta=slope_left * 1e-3)
        self.assertTrue(math.isnan(inverse_langevin(float("nan"))))

        # Non-finite spring vectors raise ValueError
        bad_vec = np.array([1.0, float("nan"), 0.0])
        for ev in (hookean, ng_scaled):
            with self.assertRaises(ValueError):
                ev.evaluate_spring_energy(bad_vec, n_c)
            with self.assertRaises(ValueError):
                ev.evaluate_spring_force(bad_vec, n_c)
            with self.assertRaises(ValueError):
                ev.evaluate_spring_stiffness(bad_vec, n_c)
            with self.assertRaises(ValueError):
                ev.evaluate_stress_contribution(bad_vec, 0, 1, n_c)

    def test_triclinic_deformation_and_frame_objectivity(self) -> None:
        """Verify MEHPSimulator under simple shear and general triclinic deformation."""
        sim_eq = MEHPSimulator(self.saturated_universe)
        sim_eq.run(MEHPLinearSolverConfig())
        vol = self.saturated_universe.get_volume()
        g_eq = float(np.sum(sim_eq.get_gamma_factors(1.0))) / vol
        stress_eq = np.asarray(sim_eq.get_stress_tensor(), dtype=float)
        self.assertAlmostEqual(float(np.trace(stress_eq)), g_eq, places=8)

        deformation = np.array(
            [
                [1.12, 0.30, -0.15],
                [0.05, 0.94, 0.22],
                [-0.08, 0.10, 1.0],
            ],
            dtype=float,
        )
        deformation /= np.linalg.det(deformation) ** (1.0 / 3.0)
        tri_box = self.saturated_universe.get_box().deformed_by(deformation)
        sim_tri = copy.copy(sim_eq)
        sim_tri.deform_to(tri_box)
        sim_tri.run(MEHPLinearSolverConfig())
        stress_tri = np.asarray(sim_tri.get_stress_tensor(), dtype=float)
        expected = (deformation @ stress_eq @ deformation.T) / np.linalg.det(
            deformation
        )
        np.testing.assert_allclose(stress_tri, expected, rtol=1e-6, atol=1e-9)

        theta = 0.6
        rotation = np.array(
            [
                [np.cos(theta), -np.sin(theta), 0.0],
                [np.sin(theta), np.cos(theta), 0.0],
                [0.0, 0.0, 1.0],
            ],
            dtype=float,
        )
        rot_box = self.saturated_universe.get_box().deformed_by(rotation @ deformation)
        sim_rot = copy.copy(sim_eq)
        sim_rot.deform_to(rot_box)
        sim_rot.run(MEHPLinearSolverConfig())
        stress_rot = np.asarray(sim_rot.get_stress_tensor(), dtype=float)
        np.testing.assert_allclose(
            stress_rot, rotation @ stress_tri @ rotation.T, atol=1e-9
        )

    def test_outputs_simplification_2d_gamma_and_custom_stress(self) -> None:
        """Test step/average outputs, simplification, 2D invariants, get_gamma, and custom evaluator stress."""
        cu = CrosslinkerUniverse()
        cu.xlink_types = [2, 2]
        cu.xlink_x = [1.0, 6.0]
        cu.xlink_y = [5.0, 5.0]
        cu.xlink_z = [5.0, 5.0]
        cu.strand_from = [0, 0, 0]
        cu.strand_to = [1, 1, 1]
        cu.beads_in_strand = [19, 19, 19]
        box = Box(10.0, 10.0, 10.0)

        ent = StrandPairEntanglements()
        ent.strand_idx_1 = [0]
        ent.strand_idx_2 = [1]
        ent.alpha_1 = [0.02]
        ent.alpha_2 = [0.5]
        ent.x = np.array([3.5])
        ent.y = np.array([5.0])
        ent.z = np.array([5.0])

        # OutputSupportingSimulation bindings & sequential multi-solver runs
        sim_seq = MEHPSimulator(box, cu, ent)
        with tempfile.TemporaryDirectory() as tmpdir:
            step_path = os.path.join(tmpdir, "step_out.txt")
            avg_path = os.path.join(tmpdir, "avg_out.txt")

            oc_step = OutputConfiguration()
            oc_step.int_values = [ComputedIntValues.STEP]
            oc_step.double_values = [
                ComputedDoubleValues.TIME,
                ComputedDoubleValues.PRESSURE,
                ComputedDoubleValues.STRESS_XX,
            ]
            oc_step.filename = step_path
            oc_step.output_every = 1

            oc_avg = OutputConfiguration()
            oc_avg.int_values = [ComputedIntValues.STEP]
            oc_avg.double_values = [ComputedDoubleValues.PRESSURE]
            oc_avg.filename = avg_path
            oc_avg.output_every = 1
            oc_avg.use_every = 1

            sim_seq.config_step_output([oc_step])
            sim_seq.config_average_output([oc_avg])
            self.assertTrue(sim_seq.has_outputs())

            sl_cfg = MEHPSlipLinkSolverConfig()
            sl_cfg.slip_mode = SlipMode.SLIDING
            sl_cfg.one_over_spring_partition_upper_limit = 1.5
            sl_cfg.max_nr_of_steps = 20
            res_sl = sim_seq.run(sl_cfg)
            self.assertAlmostEqual(
                res_sl.one_over_spring_partition_upper_limit_used, 1.5
            )

            # Subsequent linear run must reset partition upper limit used to -1.0
            res_lin = sim_seq.run(MEHPLinearSolverConfig())
            self.assertAlmostEqual(
                res_lin.one_over_spring_partition_upper_limit_used, -1.0
            )
            self.assertAlmostEqual(
                sim_seq.get_last_solve_result().one_over_spring_partition_upper_limit_used,
                -1.0,
            )

            self.assertTrue(os.path.exists(step_path))
            self.assertTrue(os.path.exists(avg_path))
            with open(step_path, "r", encoding="utf-8") as f:
                step_lines = f.read().strip().splitlines()
            self.assertGreaterEqual(len(step_lines), 2)
            self.assertIn("Pressure", step_lines[0])

        # Custom Python evaluate_stress_tensor must NOT be bypassed after clamped slip-link solve
        class CustomStressEvaluator(MEHPForceEvaluator):
            def __init__(self) -> None:
                super().__init__()
                self.stress_calls = 0

            def is_linear(self) -> bool:
                return True

            def get_kappa(self) -> float:
                return 1.0

            def evaluate_spring_energy(
                self, spring_vec: np.ndarray, contour_length: float
            ) -> float:
                return 0.5 * float(np.dot(spring_vec, spring_vec)) / contour_length

            def evaluate_spring_force(
                self, spring_vec: np.ndarray, contour_length: float
            ) -> np.ndarray:
                return np.asarray(spring_vec, dtype=float) / contour_length

            def evaluate_stress_tensor(
                self,
                net: MEHPNetwork,
                spring_vectors: np.ndarray,
                volume: float,
                is_2d: bool,
            ) -> np.ndarray:
                self.stress_calls += 1
                return np.eye(3) * 42.0

        sim_custom = MEHPSimulator(box, cu, ent)
        sl_cfg_custom = MEHPSlipLinkSolverConfig()
        sl_cfg_custom.slip_mode = SlipMode.SLIDING
        sl_cfg_custom.one_over_spring_partition_upper_limit = 1.5
        sl_cfg_custom.max_nr_of_steps = 10
        sim_custom.run(sl_cfg_custom)
        self.assertGreater(
            sim_custom.get_last_solve_result().one_over_spring_partition_upper_limit_used,
            0.0,
        )
        custom_eval = CustomStressEvaluator()
        sim_custom.set_force_evaluator(custom_eval)
        custom_stress = np.asarray(sim_custom.get_stress_tensor(), dtype=float)
        self.assertEqual(custom_eval.stress_calls, 1)
        np.testing.assert_allclose(custom_stress, np.eye(3) * 42.0)
        self.assertAlmostEqual(sim_custom.get_pressure(), 42.0)

        # simplify_network and unlink_bifunctional_links
        sim_simp = MEHPSimulator(box, cu, ent)
        n_links_before = sim_simp.get_nr_of_links()
        unlinked = sim_simp.unlink_bifunctional_links(entanglements_only=True)
        self.assertGreaterEqual(unlinked, 0)
        self.assertLessEqual(sim_simp.get_nr_of_links(), n_links_before)

        sim_simp2 = MEHPSimulator(self.saturated_universe)
        sim_simp2.run()
        simplified = sim_simp2.simplify_network(
            StructureSimplificationMode.INACTIVE_THEN_X2F, tolerance=1e-6
        )
        self.assertGreaterEqual(simplified, 0)
        sim_simp2.validate_network()

        # get_gamma() respects config_mean_bond_length
        sim_gamma = MEHPSimulator(box, cu)
        g_unit = sim_gamma.get_gamma_factor(1.0)
        sim_gamma.config_mean_bond_length(2.0)
        self.assertAlmostEqual(sim_gamma.get_gamma(), 0.25 * g_unit, places=10)
        self.assertAlmostEqual(
            sim_gamma.get_gamma(), sim_gamma.get_gamma_factor(-1.0), places=10
        )

        # 2D invariant preserved in add_slip_links and deform_to
        sim_2d = MEHPSimulator(box, cu, is_2d=True)
        added = sim_2d.add_slip_links(
            [0], [1], np.array([3.5]), np.array([5.0]), np.array([4.25])
        )
        self.assertEqual(added, 1)
        np.testing.assert_allclose(
            sim_2d.get_initial_coordinates()[2::3], 0.0, atol=1e-15
        )
        np.testing.assert_allclose(
            sim_2d.get_current_displacements()[2::3], 0.0, atol=1e-15
        )
        sim_2d.deform_to(
            box.deformed_by(
                np.array([[1.1, 0.0, 0.2], [0.0, 1.0, 0.1], [0.0, 0.0, 1.2]])
            )
        )
        np.testing.assert_allclose(
            sim_2d.get_initial_coordinates()[2::3], 0.0, atol=1e-15
        )
        np.testing.assert_allclose(
            sim_2d.get_current_displacements()[2::3], 0.0, atol=1e-15
        )

        # Validation rejects invalid bond lengths and NaN displacements, and Axis is required
        with self.assertRaises(ValueError):
            sim_gamma.config_mean_bond_length(0.0)
        with self.assertRaises(ValueError):
            sim_gamma.config_mean_squared_bond_length(-1.0)
        bad_u = np.array(sim_gamma.get_current_displacements(), copy=True)
        bad_u[0] = float("nan")
        with self.assertRaises(ValueError):
            sim_gamma.set_current_displacements(bad_u)
        with self.assertRaises(TypeError):
            sim_gamma.get_gamma_factors_in_dir(0)  # type: ignore[arg-type]

    def test_unconverged_solvers_raise_unless_asked_to_return(self):
        for config in (
            MEHPLinearSolverConfig(max_iterations=1, cg_fallback_max_iterations=0),
            MEHPSlipLinkSolverConfig(max_nr_of_steps=1),
        ):
            with self.subTest(config=type(config).__name__):
                generator = MCUniverseGenerator(10.0, 10.0, 10.0)
                generator.set_seed(4)
                generator.add_crosslinkers(50, 4)
                generator.add_strands(100, [20] * 100)
                generator.link_strands_to_conversion(0.9)
                net = MEHPNetwork.from_universe(generator.get_universe())

                with self.assertRaisesRegex(RuntimeError, "did not converge"):
                    MEHPSimulator(net).run(config)

                config.non_convergence_behaviour = NonConvergenceBehaviour.RETURN
                sim = MEHPSimulator(net)
                sim.run(config)
                self.assertEqual(sim.get_exit_reason(), ExitReason.MAX_STEPS)

    def test_nonlinear_solver_defaults_and_equilibrium_check(self):
        """Regression: defaults changed to NEWTON_CG/THROW; non-equilibrium raises."""
        default_cfg = MEHPNonlinearSolverConfig()
        self.assertEqual(default_cfg.algorithm, NonlinearSolverAlgorithm.NEWTON_CG)
        self.assertEqual(
            default_cfg.non_convergence_behaviour, NonConvergenceBehaviour.THROW
        )
        self.assertEqual(default_cfg.max_relative_residual, 1e-3)
        self.assertEqual(MEHPLinearSolverConfig().residual_reduction, 1e-9)

        generator = MCUniverseGenerator(10.0, 10.0, 10.0)
        generator.set_seed(4)
        generator.add_crosslinkers(50, 4)
        generator.add_strands(100, [20] * 100)
        generator.link_strands_to_conversion(0.9)
        net = MEHPNetwork.from_universe(generator.get_universe())

        config = MEHPNonlinearSolverConfig()
        config.algorithm = NonlinearSolverAlgorithm.LD_MMA
        config.max_nr_of_steps = 3
        with self.assertRaises(RuntimeError):
            MEHPSimulator(net).run(config)

        config.non_convergence_behaviour = NonConvergenceBehaviour.RETURN
        sim = MEHPSimulator(net)
        sim.run(config)
        self.assertEqual(sim.get_exit_reason(), ExitReason.MAX_STEPS)

    def test_free_chains_left_out_without_entanglements(self):
        """Regression: free chains carry no stress, so NONE mode omits them by default."""
        generator = MCUniverseGenerator(15.0, 15.0, 15.0)
        generator.set_seed(4)
        generator.add_crosslinkers(20, 4)
        generator.add_strands(60, [20] * 60)
        generator.link_strands_to_conversion(0.5)
        # leave some strands entirely unconnected (free chains)
        generator.add_strands(10, [20] * 10)

        default_net = generator.get_mehp_network(
            entanglement_mode=EntanglementMode.NONE
        )
        with_free = generator.get_mehp_network(
            entanglement_mode=EntanglementMode.NONE, include_free_chains=True
        )
        # with the other modes, free chains are always kept
        merged_net = generator.get_mehp_network(
            entanglement_mode=EntanglementMode.MERGED_LINKS
        )
        self.assertEqual(merged_net.nr_of_strands, with_free.nr_of_strands)
        self.assertLess(default_net.nr_of_strands, with_free.nr_of_strands)
        self.assertGreaterEqual(with_free.nr_of_strands - default_net.nr_of_strands, 10)

    def test_unmet_minimum_nr_of_entanglements_raises(self):
        generator = MCUniverseGenerator(100.0, 100.0, 100.0)
        generator.set_seed(4)
        generator.add_crosslinkers(10, 4)
        generator.add_strands(20, [20] * 20)
        generator.link_strands_to_conversion(0.9)
        universe = generator.get_universe()

        # hardly any beads are within this distance of each other
        with self.assertRaisesRegex(RuntimeError, "fewer than the minimum"):
            MEHPNetwork.from_universe_with_random_entanglements(
                universe, 100, 0.01, min_nr_of_entanglements=100, seed="1"
            )

    def test_slip_link_solver_can_be_rerun_on_equilibrated_network(self):
        generator = MCUniverseGenerator(10.0, 10.0, 10.0)
        generator.set_seed(4)
        generator.add_crosslinkers(50, 4)
        generator.add_strands(100, [20] * 100)
        generator.link_strands_to_conversion(0.9)
        sim = MEHPSimulator(MEHPNetwork.from_universe(generator.get_universe()))

        config = MEHPSlipLinkSolverConfig()
        config.max_nr_of_steps = 100000
        config.xtol = 1e-10
        sim.run(config)
        self.assertEqual(sim.get_exit_reason(), ExitReason.X_TOLERANCE)

        # the force residual is at round-off level now: a relative tolerance
        # cannot be reached any more, which must not count as non-convergence
        for _ in range(2):
            sim.run(config)
            self.assertEqual(sim.get_exit_reason(), ExitReason.X_TOLERANCE)

    def test_unmet_minimum_nr_of_slip_links_raises(self):
        generator = MCUniverseGenerator(100.0, 100.0, 100.0)
        generator.set_seed(4)
        generator.add_crosslinkers(10, 4)
        generator.add_strands(20, [20] * 20)
        generator.link_strands_to_conversion(0.9)
        sim = MEHPSimulator(MEHPNetwork.from_universe(generator.get_universe()))

        # nothing to sample at all
        with self.assertRaises(RuntimeError):
            sim.randomly_add_slip_links(0, cutoff=4.0, min_nr_of_entanglements=1)
        # nothing within the (tiny) cutoff
        with self.assertRaises(RuntimeError):
            sim.randomly_add_slip_links(
                50, cutoff=0.01, min_nr_of_entanglements=50, seed="1"
            )
        # an unmet maximum is no error
        sim.randomly_add_slip_links(50, cutoff=0.01, seed="1")

    def test_unmet_minimum_without_sampling_raises(self):
        generator = MCUniverseGenerator(100.0, 100.0, 100.0)
        generator.set_seed(4)
        generator.add_crosslinkers(10, 4)
        generator.add_strands(20, [20] * 20)
        generator.link_strands_to_conversion(0.9)
        with self.assertRaises(RuntimeError):
            MEHPNetwork.from_universe_with_random_entanglements(
                generator.get_universe(), 0, 1.0, min_nr_of_entanglements=1, seed="1"
            )
