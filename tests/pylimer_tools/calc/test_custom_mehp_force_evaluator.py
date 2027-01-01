import gc
import os
import sys
import unittest

import numpy as np

from pylimer_tools_cpp import (
    Box,
    HookeanForceEvaluator,
    LinearSystemMEHPSolver,
    MEHPForceEvaluator,
    MEHPNetwork,
    MEHPNonlinearSolverConfig,
    MEHPSimulator,
    NonlinearSolverAlgorithm,
    NonGaussianSpringForceEvaluator,
    NonlinearOptimizationSolver,
    StructureSimplificationMode,
    inverse_langevin,
)

if __name__ == "__main__":
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../../"))

from tests.pylimer_tools.universe_using_test_case import UniverseUsingTestCase


class CustomHookeanEvaluator(MEHPForceEvaluator):
    """Stateless custom evaluator implementing only per-spring energy and force."""

    def __init__(self, kappa: float = 1.0) -> None:
        super().__init__()
        self.kappa = float(kappa)

    def get_kappa(self) -> float:
        return self.kappa

    def evaluate_spring_energy(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> float:
        vec = np.asarray(spring_vec, dtype=np.float64)
        return float(0.5 * self.kappa * np.dot(vec, vec) / contour_length)

    def evaluate_spring_force(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> np.ndarray:
        vec = np.asarray(spring_vec, dtype=np.float64)
        return (self.kappa / contour_length) * vec


class VectorizedHookeanEvaluator(MEHPForceEvaluator):
    """Stateless custom evaluator overriding vectorized network energy/gradient."""

    def __init__(self, kappa: float = 1.0) -> None:
        super().__init__()
        self.kappa = float(kappa)
        self.vectorized_call_count = 0

    def get_kappa(self) -> float:
        return self.kappa

    def evaluate_spring_energy(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> float:
        vec = np.asarray(spring_vec, dtype=np.float64)
        return float(0.5 * self.kappa * np.dot(vec, vec) / contour_length)

    def evaluate_spring_force(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> np.ndarray:
        vec = np.asarray(spring_vec, dtype=np.float64)
        return (self.kappa / contour_length) * vec

    def evaluate_network_energy_and_gradient(
        self,
        net: MEHPNetwork,
        spring_vectors: np.ndarray,
        is_2d: bool,
        compute_gradient: bool,
    ) -> tuple[float, np.ndarray | None]:
        self.vectorized_call_count += 1
        nr_springs = net.nr_of_springs
        vecs = (
            np.asarray(spring_vectors, dtype=np.float64).reshape(nr_springs, 3).copy()
        )
        if is_2d:
            vecs[:, 2] = 0.0
        inv_n = 1.0 / np.asarray(net.spring_contour_length, dtype=np.float64)
        energy = float(0.5 * self.kappa * np.sum(np.sum(vecs * vecs, axis=1) * inv_n))
        if not compute_gradient:
            return (energy, None)

        forces = (self.kappa * inv_n)[:, None] * vecs
        grad = np.zeros((net.nr_of_links, 3), dtype=np.float64)
        idx_a = np.asarray(net.spring_index_a, dtype=np.int64)
        idx_b = np.asarray(net.spring_index_b, dtype=np.int64)
        valid = (idx_a >= 0) & (idx_b >= 0)
        np.add.at(grad, idx_a[valid], -forces[valid])
        np.add.at(grad, idx_b[valid], forces[valid])
        if is_2d:
            grad[:, 2] = 0.0
        return (energy, grad.reshape(-1))


class QuarticNonlinearEvaluator(MEHPForceEvaluator):
    """Stateless anharmonic spring evaluator E = 0.5*k/N*r^2 + 0.25*a/N^3*r^4."""

    def __init__(self, kappa: float = 1.0, alpha: float = 0.25) -> None:
        super().__init__()
        self.kappa = float(kappa)
        self.alpha = float(alpha)

    def get_kappa(self) -> float:
        return self.kappa

    def evaluate_spring_energy(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> float:
        vec = np.asarray(spring_vec, dtype=np.float64)
        r2 = float(np.dot(vec, vec))
        return 0.5 * self.kappa * r2 / contour_length + 0.25 * self.alpha * (
            r2 * r2
        ) / (contour_length**3)

    def evaluate_spring_force(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> np.ndarray:
        vec = np.asarray(spring_vec, dtype=np.float64)
        r2 = float(np.dot(vec, vec))
        coeff = (self.kappa / contour_length) + (self.alpha * r2 / (contour_length**3))
        return coeff * vec


class TestCustomMEHPForceEvaluator(UniverseUsingTestCase):
    def test_custom_force_evaluator_instantiation(self) -> None:
        """Test stateless custom force evaluator properties and single-spring methods."""
        custom_evaluator = CustomHookeanEvaluator(kappa=1.5)
        self.assertIsInstance(custom_evaluator, MEHPForceEvaluator)
        self.assertFalse(custom_evaluator.is_linear())
        self.assertAlmostEqual(custom_evaluator.get_kappa(), 1.5)

        spring_vec = np.array([1.2, -0.4, 0.8])
        contour_length = 4.0
        builtin = HookeanForceEvaluator(1.5)

        self.assertAlmostEqual(
            custom_evaluator.evaluate_spring_energy(spring_vec, contour_length),
            builtin.evaluate_spring_energy(spring_vec, contour_length),
        )
        np.testing.assert_allclose(
            custom_evaluator.evaluate_spring_force(spring_vec, contour_length),
            builtin.evaluate_spring_force(spring_vec, contour_length),
        )
        np.testing.assert_allclose(
            custom_evaluator.evaluate_spring_stiffness(spring_vec, contour_length),
            builtin.evaluate_spring_stiffness(spring_vec, contour_length),
            atol=1e-7,
        )
        self.assertAlmostEqual(
            custom_evaluator.evaluate_stress_contribution(
                spring_vec, 0, 2, contour_length
            ),
            builtin.evaluate_stress_contribution(spring_vec, 0, 2, contour_length),
        )

    def test_custom_force_evaluator_with_simulator(self) -> None:
        """Test stateless custom force evaluator works with MEHPSimulator."""
        custom_evaluator = CustomHookeanEvaluator(kappa=1.0)
        net = MEHPNetwork.from_universe(self.universe)
        sim = MEHPSimulator(net, custom_evaluator, is_2d=False)

        config = MEHPNonlinearSolverConfig()
        config.algorithm = NonlinearSolverAlgorithm.LD_LBFGS
        config.max_nr_of_steps = 1000
        config.xtol = 1e-12
        config.ftol = 1e-9

        result = sim.run(config)

        self.assertTrue(sim.get_simulation_has_run())
        self.assertGreater(result.nr_of_iterations, 0)
        self.assertGreater(sim.get_nr_of_iterations(), 0)

        nr_springs = sim.get_nr_of_springs()
        self.assertGreater(nr_springs, 0)
        self.assertEqual(len(sim.get_spring_lengths()), nr_springs)

    def test_custom_vs_builtin_evaluator(self) -> None:
        """Test that stateless custom evaluator matches HookeanForceEvaluator."""
        kappa = 1.0
        config = MEHPNonlinearSolverConfig()
        config.algorithm = NonlinearSolverAlgorithm.LD_LBFGS
        config.max_nr_of_steps = 5000
        config.xtol = 1e-12
        config.ftol = 1e-12

        net_custom = MEHPNetwork.from_universe(self.universe)
        sim_custom = MEHPSimulator(
            net_custom, CustomHookeanEvaluator(kappa=kappa), is_2d=False
        )
        sim_custom.run(config)

        net_builtin = MEHPNetwork.from_universe(self.universe)
        sim_builtin = MEHPSimulator(
            net_builtin, HookeanForceEvaluator(kappa), is_2d=False
        )
        sim_builtin.run(config)

        np.testing.assert_allclose(
            np.array(sim_custom.get_spring_lengths()),
            np.array(sim_builtin.get_spring_lengths()),
            rtol=1e-4,
            atol=1e-6,
        )
        self.assertAlmostEqual(
            sim_custom.get_gamma_factor(), sim_builtin.get_gamma_factor(), places=4
        )
        self.assertAlmostEqual(
            sim_custom.get_energy(), sim_builtin.get_energy(), places=6
        )
        np.testing.assert_allclose(
            sim_custom.get_stress_tensor(),
            sim_builtin.get_stress_tensor(),
            rtol=1e-4,
            atol=1e-6,
        )

    def test_vectorized_network_energy_and_gradient_override(self) -> None:
        """Test overriding evaluate_network_energy_and_gradient in Python."""
        kappa = 1.5
        vec_eval = VectorizedHookeanEvaluator(kappa=kappa)
        builtin_eval = HookeanForceEvaluator(kappa)

        net = MEHPNetwork.from_universe(self.saturated_universe)
        sim_ref = MEHPSimulator(net, builtin_eval, is_2d=False)
        sim_ref.deform_to(Box(11.5, 9.5, 10.2))
        spring_vecs = sim_ref.get_spring_vectors()
        deformed_net = sim_ref.get_network()

        for is_2d in (False, True):
            e_vec, g_vec = vec_eval.evaluate_network_energy_and_gradient(
                deformed_net, spring_vecs, is_2d, True
            )
            e_ref, g_ref = builtin_eval.evaluate_network_energy_and_gradient(
                deformed_net, spring_vecs, is_2d, True
            )
            self.assertAlmostEqual(e_vec, e_ref, places=10)
            self.assertIsNotNone(g_vec)
            self.assertIsNotNone(g_ref)
            np.testing.assert_allclose(g_vec, g_ref, rtol=1e-10, atol=1e-10)

            e_vec_ng, g_vec_ng = vec_eval.evaluate_network_energy_and_gradient(
                deformed_net, spring_vecs, is_2d, False
            )
            self.assertAlmostEqual(e_vec_ng, e_ref, places=10)
            self.assertIsNone(g_vec_ng)

        vec_eval.vectorized_call_count = 0
        sim_vec = MEHPSimulator(deformed_net, vec_eval, is_2d=False)
        config = MEHPNonlinearSolverConfig()
        config.algorithm = NonlinearSolverAlgorithm.LD_LBFGS
        config.max_nr_of_steps = 5000
        config.xtol = 1e-12
        config.ftol = 1e-12
        sim_vec.run(NonlinearOptimizationSolver(config))

        self.assertGreater(vec_eval.vectorized_call_count, 0)

        sim_ref.run()
        self.assertAlmostEqual(sim_vec.get_energy(), sim_ref.get_energy(), places=6)
        self.assertAlmostEqual(
            sim_vec.get_gamma_factor(), sim_ref.get_gamma_factor(), places=4
        )
        np.testing.assert_allclose(
            sim_vec.get_stress_tensor(),
            sim_ref.get_stress_tensor(),
            rtol=1e-4,
            atol=1e-6,
        )

    def test_set_force_evaluator_and_stateless_reuse(self) -> None:
        """Test set_force_evaluator and reusing one stateless evaluator across simulators."""
        sim1 = MEHPSimulator(self.universe)
        shared_evaluator = CustomHookeanEvaluator(kappa=2.0)
        sim1.set_force_evaluator(shared_evaluator)
        self.assertAlmostEqual(sim1.get_force_evaluator().get_kappa(), 2.0)

        sim2 = MEHPSimulator(self.saturated_universe)
        sim2.set_force_evaluator(shared_evaluator)

        sim1.run()
        sim2.run()

        self.assertGreater(sim1.get_nr_of_iterations(), 0)
        self.assertGreater(sim2.get_nr_of_iterations(), 0)

    def test_nonlinear_custom_evaluator_and_lifetime(self) -> None:
        """Test genuine nonlinear evaluator, stiffness finite differences, and lifetime."""
        evaluator = QuarticNonlinearEvaluator(kappa=1.2, alpha=0.5)
        spring_vec = np.array([1.5, -0.5, 0.25])
        contour_length = 2.0
        stiffness = evaluator.evaluate_spring_stiffness(spring_vec, contour_length)
        r2 = float(np.dot(spring_vec, spring_vec))
        expected_stiffness = (
            1.2 / contour_length + 0.5 * r2 / (contour_length**3)
        ) * np.eye(3) + (2.0 * 0.5 / (contour_length**3)) * np.outer(
            spring_vec, spring_vec
        )
        np.testing.assert_allclose(stiffness, expected_stiffness, rtol=1e-5, atol=1e-6)

        def build_sim() -> MEHPSimulator:
            net = MEHPNetwork.from_universe(self.saturated_universe)
            return MEHPSimulator(net, QuarticNonlinearEvaluator(kappa=1.2, alpha=0.5))

        sim = build_sim()
        gc.collect()
        sim.deform_to(Box(11.0, 10.0, 10.0))
        res = sim.run()
        self.assertTrue(sim.get_simulation_has_run())
        self.assertGreater(res.nr_of_iterations, 0)
        self.assertGreater(sim.get_energy(), 0.0)
        stress = sim.get_stress_tensor()
        np.testing.assert_allclose(stress, stress.T, atol=1e-12)

    def test_custom_vs_builtin_nongaussian_with_kappa(self) -> None:
        """Test custom Padé evaluator matches NonGaussianSpringForceEvaluator(kappa, bond_length)."""

        class CustomNonGaussianEvaluator(MEHPForceEvaluator):
            def __init__(self, kappa: float, bond_length: float) -> None:
                super().__init__()
                self.kappa = float(kappa)
                self.bond_length = float(bond_length)
                self.x_c = 0.99999
                denom_c = (1.0 - self.x_c**2) * (1.0 + 0.5 * self.x_c**2)
                self.beta_c = (3.0 * self.x_c) / denom_c
                self.dbeta_c = (3.0 * (1.0 + 0.5 * self.x_c**2 + 1.5 * self.x_c**4)) / (
                    denom_c**2
                )
                self.energy_c = np.log1p(0.5 * self.x_c**2) - np.log1p(-(self.x_c**2))

            def get_kappa(self) -> float:
                return self.kappa

            def evaluate_spring_energy(
                self, spring_vec: np.ndarray, contour_length: float
            ) -> float:
                r = float(np.linalg.norm(spring_vec))
                if r <= 0.0 or self.kappa == 0.0:
                    return 0.0
                x = r / (contour_length * self.bond_length)
                if x <= self.x_c:
                    x2 = x * x
                    return float(
                        self.kappa
                        * contour_length
                        * (np.log1p(0.5 * x2) - np.log1p(-x2))
                    )
                dx = x - self.x_c
                return float(
                    self.kappa
                    * contour_length
                    * (self.energy_c + self.beta_c * dx + 0.5 * self.dbeta_c * dx * dx)
                )

            def evaluate_spring_force(
                self, spring_vec: np.ndarray, contour_length: float
            ) -> np.ndarray:
                vec = np.asarray(spring_vec, dtype=np.float64)
                r = float(np.linalg.norm(vec))
                if r <= 0.0 or self.kappa == 0.0:
                    return np.zeros(3, dtype=np.float64)
                x = r / (contour_length * self.bond_length)
                return ((self.kappa / self.bond_length) * inverse_langevin(x) / r) * vec

        kappa = 2.5
        l_kuhn = 1.7
        builtin = NonGaussianSpringForceEvaluator(kappa, l_kuhn)
        custom = CustomNonGaussianEvaluator(kappa, l_kuhn)

        for spring_vec in (
            np.array([0.8, -0.4, 0.3]),
            np.array([17.5, 0.0, 0.0]),
        ):
            np.testing.assert_allclose(
                custom.evaluate_spring_energy(spring_vec, 10.0),
                builtin.evaluate_spring_energy(spring_vec, 10.0),
                rtol=1e-12,
                atol=1e-12,
            )
            np.testing.assert_allclose(
                custom.evaluate_spring_force(spring_vec, 10.0),
                builtin.evaluate_spring_force(spring_vec, 10.0),
                rtol=1e-12,
            )

        net = MEHPNetwork.from_universe(self.saturated_universe)
        # Newton-CG, as LBFGS steps into the overstretched regime here
        cfg = MEHPNonlinearSolverConfig()
        cfg.algorithm = NonlinearSolverAlgorithm.NEWTON_CG
        cfg.xtol = 1e-12
        cfg.ftol = 1e-12

        sim_builtin = MEHPSimulator(net, builtin, is_2d=False)
        sim_builtin.deform_to(Box(11.5, 9.5, 10.0))
        sim_builtin.run(cfg)

        sim_custom = MEHPSimulator(net, custom, is_2d=False)
        sim_custom.deform_to(Box(11.5, 9.5, 10.0))
        sim_custom.run(cfg)

        self.assertAlmostEqual(
            sim_custom.get_energy(), sim_builtin.get_energy(), places=8
        )
        np.testing.assert_allclose(
            sim_custom.get_stress_tensor(),
            sim_builtin.get_stress_tensor(),
            rtol=1e-5,
            atol=1e-7,
        )

    def test_vectorized_validation_and_custom_stress_override(self) -> None:
        """Test input validation on overridden evaluator and custom evaluate_stress_tensor."""

        class CustomStressEvaluator(VectorizedHookeanEvaluator):
            def __init__(self, kappa: float = 2.0) -> None:
                super().__init__(kappa=kappa)
                self.stress_call_count = 0

            def evaluate_stress_tensor(
                self,
                net: MEHPNetwork,
                spring_vectors: np.ndarray,
                volume: float,
                is_2d: bool,
            ) -> np.ndarray:
                self.stress_call_count += 1
                vecs = np.asarray(spring_vectors, dtype=np.float64).reshape(
                    net.nr_of_springs, 3
                )
                if is_2d:
                    vecs = vecs.copy()
                    vecs[:, 2] = 0.0
                inv_n = 1.0 / np.asarray(net.spring_contour_length, dtype=np.float64)
                forces = (self.kappa * inv_n)[:, None] * vecs
                return (vecs.T @ forces) / volume

        net = MEHPNetwork.from_universe(self.universe)
        ev = CustomStressEvaluator(kappa=1.8)
        builtin = HookeanForceEvaluator(1.8)

        # C++ trampoline dispatch must validate sizes, finiteness, and volume before calling Python overrides
        with self.assertRaises(ValueError):
            MEHPForceEvaluator.evaluate_network_energy_and_gradient(
                ev, net, np.zeros(2), False, True
            )
        bad_vecs = np.zeros(3 * net.nr_of_springs)
        bad_vecs[0] = np.nan
        with self.assertRaises(ValueError):
            MEHPForceEvaluator.evaluate_network_energy_and_gradient(
                ev, net, bad_vecs, False, True
            )
        with self.assertRaises(ValueError):
            MEHPForceEvaluator.evaluate_stress_tensor(ev, net, bad_vecs, 100.0, False)
        with self.assertRaises(ValueError):
            MEHPForceEvaluator.evaluate_stress_tensor(
                ev, net, np.zeros(3 * net.nr_of_springs), 0.0, False
            )

        # Verify MEHPSimulator.get_stress_tensor() dispatches through C++ to Python's evaluate_stress_tensor
        sim_custom = MEHPSimulator(net, ev)
        sim_builtin = MEHPSimulator(net, builtin)
        np.testing.assert_allclose(
            sim_custom.get_stress_tensor(),
            sim_builtin.get_stress_tensor(),
            rtol=1e-12,
        )
        self.assertGreaterEqual(ev.stress_call_count, 1)

    def test_spring_vectors_may_outlive_the_override(self) -> None:
        """Arrays passed to Python overrides must own their memory."""

        class RecordingEvaluator(VectorizedHookeanEvaluator):
            def __init__(self) -> None:
                super().__init__(kappa=1.0)
                self.kept: list[np.ndarray] = []
                self.snapshots: list[np.ndarray] = []

            def keep(self, spring_vectors: np.ndarray) -> None:
                self.kept.append(spring_vectors)
                self.snapshots.append(spring_vectors.copy())

            def evaluate_network_energy_and_gradient(
                self,
                net: MEHPNetwork,
                spring_vectors: np.ndarray,
                is_2d: bool,
                compute_gradient: bool,
            ) -> tuple[float, np.ndarray | None]:
                self.keep(spring_vectors)
                return super().evaluate_network_energy_and_gradient(
                    net, spring_vectors, is_2d, compute_gradient
                )

            def evaluate_stress_tensor(
                self,
                net: MEHPNetwork,
                spring_vectors: np.ndarray,
                volume: float,
                is_2d: bool,
            ) -> np.ndarray:
                self.keep(spring_vectors)
                return np.eye(3)

        evaluator = RecordingEvaluator()
        sim = MEHPSimulator(
            MEHPNetwork.from_universe(self.saturated_universe), evaluator
        )
        sim.deform_to(Box(11.0, 10.0, 10.0))
        sim.run(MEHPNonlinearSolverConfig())
        sim.get_stress_tensor()
        del sim
        gc.collect()

        self.assertGreater(len(evaluator.kept), 2)
        for kept, snapshot in zip(evaluator.kept, evaluator.snapshots):
            self.assertTrue(kept.flags.owndata)
            self.assertFalse(kept.flags.writeable)
            np.testing.assert_array_equal(kept, snapshot)

    def test_gradient_may_need_conversion(self) -> None:
        """Gradients returned as lists or float32 arrays are converted."""
        net = MEHPNetwork.from_universe(self.saturated_universe)
        spring_vectors = net.evaluate_spring_vectors(np.zeros(3 * net.nr_of_links))
        _, expected = HookeanForceEvaluator(1.0).evaluate_network_energy_and_gradient(
            net, spring_vectors
        )
        for convert in (list, lambda g: g.astype(np.float32), lambda g: g):

            class ConvertingEvaluator(VectorizedHookeanEvaluator):
                def evaluate_network_energy_and_gradient(self, *args):
                    energy, gradient = super().evaluate_network_energy_and_gradient(
                        *args
                    )
                    return energy, convert(gradient)

            _, gradient = MEHPForceEvaluator.evaluate_network_energy_and_gradient(
                ConvertingEvaluator(), net, spring_vectors
            )
            np.testing.assert_allclose(gradient, expected, rtol=1e-6, atol=1e-6)


class TestInPlaceDisplacements(UniverseUsingTestCase):
    """The functions documented to update `u` in-place must do so, or raise."""

    def setUp(self) -> None:
        super().setUp()
        self.net = MEHPNetwork.from_universe(self.saturated_universe)
        self.size = 3 * self.net.nr_of_links
        self.target_box = Box(20.0, 10.0, 10.0)

    def calls(self, u):
        """All bindings that update `u`"""
        yield lambda: self.net.deform_to(self.target_box, u)
        yield lambda: self.net.simplify(
            u, StructureSimplificationMode.INACTIVE_ONLY, 1e-9
        )
        yield lambda: LinearSystemMEHPSolver().solve(
            self.net, u, HookeanForceEvaluator(1.0)
        )

    def test_updates_contiguous_and_strided_arrays(self) -> None:
        reference = np.zeros(self.size)
        LinearSystemMEHPSolver().solve(self.net, reference, HookeanForceEvaluator(1.0))
        self.assertGreater(np.linalg.norm(reference), 0.0)

        buffer = np.zeros(2 * self.size)
        LinearSystemMEHPSolver().solve(
            self.net, buffer[::2], HookeanForceEvaluator(1.0)
        )
        np.testing.assert_array_equal(buffer[::2], reference)
        np.testing.assert_array_equal(buffer[1::2], 0.0)

    def test_rejects_arrays_which_cannot_be_updated(self) -> None:
        read_only = np.zeros(self.size)
        read_only.flags.writeable = False
        coordinates = np.array(self.net.coordinates)
        for u, error in (
            (read_only, ValueError),
            (np.zeros((self.size // 3, 3)), ValueError),
            (np.zeros(self.size, dtype=np.float32), TypeError),
            (np.zeros(self.size, dtype=np.int64), TypeError),
            ([0.0] * self.size, TypeError),
        ):
            for call in self.calls(u):
                with self.assertRaises(error):
                    call()
        # rejected before anything has been modified
        self.assertEqual(3 * self.net.nr_of_links, self.size)
        np.testing.assert_array_equal(self.net.coordinates, coordinates)

    def test_removed_links_are_marked(self) -> None:
        # large enough to consider everything inactive
        u = np.arange(self.size, dtype=np.float64)
        self.net.simplify(u, StructureSimplificationMode.INACTIVE_ONLY, 1e9)
        remaining = 3 * self.net.nr_of_links
        self.assertLess(remaining, self.size)
        self.assertTrue(np.all(np.isfinite(u[:remaining])))
        self.assertTrue(np.all(np.isnan(u[remaining:])))


if __name__ == "__main__":
    unittest.main()
