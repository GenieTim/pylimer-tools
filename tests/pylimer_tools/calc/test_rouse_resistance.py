import math
import os
import pickle
import signal
import threading
import time
import unittest

import numpy as np

from pylimer_tools_cpp import (
    Axis,
    ResistanceDistanceAnalysis,
    RouseBrownianSimulator,
    RouseSolverType,
    RouseUnwrapMode,
    Universe,
)


class TestResistanceDistanceAnalysis(unittest.TestCase):
    def test_linear_chain_and_laplacian_queries(self) -> None:
        n = 6
        rda = ResistanceDistanceAnalysis.create_linear_chain(n)
        self.assertEqual(rda.get_nr_of_nodes(), n)
        self.assertEqual(rda.get_nr_of_edges(), n - 1)
        self.assertAlmostEqual(rda.get_total_edge_weight(), float(n - 1))
        self.assertTrue(rda.is_connected())
        self.assertEqual(rda.get_nr_of_connected_components(), 1)
        self.assertEqual(len(rda.get_connected_components()), 1)

        lap = rda.get_laplacian()
        pinned_lap = rda.get_pinned_laplacian()
        self.assertEqual(lap.shape, (n, n))
        self.assertEqual(pinned_lap.shape, (n, n))

        for i in range(n):
            for j in range(n):
                self.assertAlmostEqual(
                    rda.compute_effective_resistance(i, j), float(abs(i - j))
                )

        pairs = [(0, 1), (0, 5), (2, 4), (3, 3)]
        batched = rda.compute_effective_resistance_batched(pairs)
        np.testing.assert_allclose(batched, [1.0, 5.0, 2.0, 0.0], atol=1e-9)

        expected_k = n * (n * n - 1) / 6.0
        self.assertAlmostEqual(rda.compute_kirchhoff_index(), expected_k)
        self.assertAlmostEqual(rda.compute_kirchhoff_index_spectral(), expected_k)

    def test_factories_and_matrices(self) -> None:
        ring = ResistanceDistanceAnalysis.create_ring(8)
        self.assertAlmostEqual(ring.compute_kirchhoff_index(), (8**3 - 8) / 12.0)

        complete = ResistanceDistanceAnalysis.create_complete(5)
        self.assertAlmostEqual(complete.compute_kirchhoff_index(), 4.0)

        star = ResistanceDistanceAnalysis.create_star(4, 1)
        self.assertAlmostEqual(star.compute_kirchhoff_index(), 16.0)

        all_r = star.compute_all_pairs_effective_resistance()
        self.assertEqual(all_r.shape, (5, 5))
        tot_r = star.compute_total_resistance_per_node()
        np.testing.assert_allclose(tot_r, all_r.sum(axis=1), atol=1e-9)

        centrality = star.compute_resistance_centrality()
        self.assertGreater(centrality[0], centrality[1])

        l_plus = star.compute_moore_penrose_pseudo_inverse()
        self.assertAlmostEqual(
            5.0 * float(np.trace(l_plus)), star.compute_kirchhoff_index()
        )

        commute = star.compute_all_pairs_commute_time()
        self.assertAlmostEqual(commute[0, 1], star.compute_commute_time(0, 1))

    def test_disconnected_and_validation(self) -> None:
        rda = ResistanceDistanceAnalysis([0, 2], [1, 3], [1.0, 2.0], 4)
        self.assertFalse(rda.is_connected())
        self.assertEqual(rda.get_nr_of_connected_components(), 2)
        self.assertTrue(math.isinf(rda.compute_effective_resistance(0, 2)))
        self.assertTrue(math.isinf(rda.compute_kirchhoff_index()))
        tot = rda.compute_total_resistance_per_node()
        self.assertTrue(np.all(np.isinf(tot)))

        with self.assertRaises(ValueError):
            ResistanceDistanceAnalysis([], [], [], 0)


class TestRouseBrownianSimulator(unittest.TestCase):
    def test_parameters_positions_and_solvers(self) -> None:
        sim = RouseBrownianSimulator.create_linear_chain(
            5, gamma=2.0, k=1.5, T=1.0, dt=0.02
        )
        self.assertEqual(sim.get_nr_of_nodes(), 5)
        self.assertAlmostEqual(sim.get_gamma(), 2.0)
        self.assertAlmostEqual(sim.get_k(), 1.5)
        self.assertAlmostEqual(sim.get_temperature(), 1.0)
        self.assertAlmostEqual(sim.get_dt(), 0.02)
        self.assertAlmostEqual(sim.get_kb(), 1.0)

        sim.set_kb(2.0)
        self.assertAlmostEqual(sim.get_kb(), 2.0)
        self.assertAlmostEqual(sim.get_diffusion_coefficient(), 1.0)
        sim.set_kb(1.0)

        sim.set_solver_type(RouseSolverType.CONJUGATE_GRADIENT)
        self.assertEqual(sim.get_solver_type(), RouseSolverType.CONJUGATE_GRADIENT)
        sim.set_cg_tolerance(1e-8)
        self.assertAlmostEqual(sim.get_cg_tolerance(), 1e-8)
        sim.set_cg_max_iterations(50)
        self.assertEqual(sim.get_cg_max_iterations(), 50)
        sim.set_solver_type(RouseSolverType.DIRECT_LDLT)

        sim.initialize_linear_positions(1.0, Axis.X)
        self.assertAlmostEqual(sim.get_end_to_end_distance(), 4.0)
        np.testing.assert_allclose(
            sim.get_end_to_end_vector(), [4.0, 0.0, 0.0], atol=1e-12
        )
        sim.initialize_linear_positions(1.5, Axis.Y)
        np.testing.assert_allclose(
            sim.get_end_to_end_vector(), [0.0, 6.0, 0.0], atol=1e-12
        )
        sim.initialize_linear_positions(2.0, Axis.Z)
        np.testing.assert_allclose(
            sim.get_end_to_end_vector(), [0.0, 0.0, 8.0], atol=1e-12
        )
        with self.assertRaises(TypeError):
            sim.initialize_linear_positions(1.0, 0)  # type: ignore[arg-type]

        sim.initialize_linear_positions(1.0, Axis.X)

        flat = sim.get_positions_flattened(interleaved=True)
        self.assertEqual(flat.shape, (15,))
        sim.initialize_random_walk(1.0, seed=7)
        sim.set_positions_flattened(flat, interleaved=True)
        self.assertAlmostEqual(sim.get_end_to_end_distance(), 4.0)

    def test_stepping_and_run(self) -> None:
        sim = RouseBrownianSimulator.create_linear_chain(
            6, gamma=1.0, k=1.0, T=0.0, dt=0.05
        )
        sim.initialize_linear_positions(1.0, Axis.X)
        e0 = sim.get_potential_energy()
        sim.step_deterministic(10)
        self.assertLess(sim.get_potential_energy(), e0)

        forces = np.zeros((6, 3))
        forces[0, 0] = 6.0
        cm0 = sim.get_center_of_mass().copy()
        sim.step_deterministic_with_external_forces(forces, 20)
        cm1 = sim.get_center_of_mass()
        self.assertAlmostEqual(cm1[0] - cm0[0], 20 * 0.05 * 1.0)

        sim.set_temperature(1.0)
        sim.set_seed(123)
        cm_before_ext = sim.get_center_of_mass().copy()
        sim.step_with_external_forces(forces, 10)
        self.assertEqual(sim.get_positions().shape, (6, 3))
        self.assertTrue(np.all(np.isfinite(sim.get_positions())))
        self.assertNotAlmostEqual(
            float(sim.get_center_of_mass()[0]), float(cm_before_ext[0])
        )

        res = sim.run(total_steps=40, sample_interval=10, save_trajectory=True)
        self.assertEqual(len(res.times), 5)
        self.assertEqual(len(res.trajectory), 5)

        msd = RouseBrownianSimulator.compute_msd(res.trajectory, time_averaged=False)
        np.testing.assert_allclose(msd, res.msd, atol=1e-10)
        msd_ta = RouseBrownianSimulator.compute_msd(res.trajectory, time_averaged=True)
        self.assertEqual(len(msd_ta), 5)
        self.assertAlmostEqual(float(msd_ta[0]), 0.0, places=12)

        cm_msd = RouseBrownianSimulator.compute_center_of_mass_msd(
            res.trajectory, time_averaged=False
        )
        np.testing.assert_allclose(cm_msd, res.msd_center_of_mass, atol=1e-10)
        cm_msd_ta = RouseBrownianSimulator.compute_center_of_mass_msd(
            res.trajectory, time_averaged=True
        )
        self.assertEqual(len(cm_msd_ta), 5)
        self.assertAlmostEqual(float(cm_msd_ta[0]), 0.0, places=12)

        ee_corr = RouseBrownianSimulator.compute_end_to_end_autocorrelation(
            res.trajectory, time_averaged=True
        )
        self.assertAlmostEqual(float(ee_corr[0]), 1.0)

    def test_ring_star_and_enum(self) -> None:
        self.assertNotIsInstance(RouseSolverType.DIRECT_LDLT, int)
        ring = RouseBrownianSimulator.create_ring(6, gamma=1.0, k=1.0, T=0.0, dt=0.01)
        self.assertEqual(ring.get_nr_of_nodes(), 6)
        ring.initialize_linear_positions(1.0, Axis.Y)
        self.assertGreater(ring.get_potential_energy(), 0.0)

        star = RouseBrownianSimulator.create_star(
            3, arm_length=2, gamma=1.0, k=1.0, T=0.0, dt=0.01
        )
        self.assertEqual(star.get_nr_of_nodes(), 7)
        star.initialize_linear_positions(1.0)
        self.assertAlmostEqual(star.get_end_to_end_distance(0, 6), 6.0)

    def test_automatic_solver(self) -> None:
        sim = RouseBrownianSimulator.create_linear_chain(50)
        self.assertEqual(sim.get_solver_type(), RouseSolverType.AUTO)
        self.assertEqual(sim.get_effective_solver_type(), RouseSolverType.DIRECT_LDLT)

    def test_unwrapping_of_universe_without_image_flags(self) -> None:
        universe = Universe(10.0, 10.0, 10.0)
        zeros = [0, 0, 0]
        universe.add_atoms(
            [1, 2, 3],
            [1, 1, 1],
            [8.5, 9.5, 0.5],
            [0.0] * 3,
            [0.0] * 3,
            zeros,
            zeros,
            zeros,
        )
        universe.add_bonds([1, 2], [2, 3])
        sim = RouseBrownianSimulator.from_universe(universe)
        np.testing.assert_allclose(sim.get_positions()[:, 0], [8.5, 9.5, 10.5])
        wrapped = RouseBrownianSimulator(
            universe, unwrap_mode=RouseUnwrapMode.IMAGE_FLAGS
        )
        np.testing.assert_allclose(wrapped.get_positions()[:, 0], [8.5, 9.5, 0.5])

    def test_result_trajectory_and_pickling(self) -> None:
        sim = RouseBrownianSimulator.create_linear_chain(5)
        result = sim.run(4, save_trajectory=True)
        trajectory = result.trajectory
        self.assertEqual(len(trajectory), 5)
        self.assertTrue(np.shares_memory(trajectory[2], result.trajectory[2]))
        self.assertFalse(trajectory[2].flags.writeable)

        restored = pickle.loads(pickle.dumps(result))
        np.testing.assert_array_equal(restored.times, result.times)
        np.testing.assert_array_equal(restored.msd, result.msd)
        np.testing.assert_array_equal(
            restored.msd_center_of_mass, result.msd_center_of_mass
        )
        np.testing.assert_array_equal(
            restored.end_to_end_correlation, result.end_to_end_correlation
        )
        np.testing.assert_array_equal(restored.trajectory, trajectory)

        # the frames keep the result they belong to alive
        del result
        np.testing.assert_array_equal(restored.trajectory, trajectory)
        np.testing.assert_array_equal(trajectory[-1], sim.get_positions())

    @unittest.skipIf(os.name == "nt", "os.kill cannot send SIGINT to itself")
    def test_time_stepping_can_be_interrupted(self) -> None:
        # shells start background jobs with SIGINT ignored
        previous_handler = signal.signal(signal.SIGINT, signal.default_int_handler)
        self.addCleanup(signal.signal, signal.SIGINT, previous_handler)
        sim = RouseBrownianSimulator.create_linear_chain(100)
        for run in (sim.step, lambda n: sim.run(n, sample_interval=1000)):
            # the timer thread can only run if the GIL is released
            timer = threading.Timer(0.1, os.kill, (os.getpid(), signal.SIGINT))
            start = time.perf_counter()
            with self.assertRaises(KeyboardInterrupt):
                timer.start()
                run(3_000_000)
            self.assertLess(time.perf_counter() - start, 3.0)
            timer.join()
            sim.step(10)
            self.assertTrue(np.all(np.isfinite(sim.get_positions())))


if __name__ == "__main__":
    unittest.main()
