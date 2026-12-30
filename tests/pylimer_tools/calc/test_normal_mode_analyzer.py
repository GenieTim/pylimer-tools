#!/usr/bin/env python
import pickle
import sys
import unittest

import numpy as np
from pylimer_tools_cpp import (
    ComputeBackend,
    HybridConfig,
    KPMConfig,
    NormalModeAnalyzer,
    NormalModeSolver,
    NormalModeSpectrum,
    SLQConfig,
    Universe,
)
from scipy import sparse


class TestNormalModeAnalyzer(unittest.TestCase):
    def setUp(self):
        # 3-bead ring
        self.ring_from = [0, 1, 2]
        self.ring_to = [1, 2, 0]
        self.nma_ring = NormalModeAnalyzer(self.ring_from, self.ring_to)

        # 10-bead network with chain, ring, isolated beads
        self.net_from = [0, 1, 2, 3, 5, 6, 7]
        self.net_to = [1, 2, 3, 4, 6, 7, 5]
        self.nma_net = NormalModeAnalyzer(self.net_from, self.net_to)

    def test_matrix_properties_and_factories(self):
        self.assertEqual(self.nma_ring.size, 3)
        mat = self.nma_ring.matrix.toarray()
        self.assertEqual(mat.shape, (3, 3))
        np.testing.assert_array_equal(np.diag(mat), [2.0, 2.0, 2.0])
        self.assertEqual(self.nma_ring.num_connected_components, 1)
        self.assertEqual(self.nma_net.num_connected_components, 2)

        # from_matrix factory
        nma_from_mat = NormalModeAnalyzer.from_matrix(self.nma_ring.matrix)
        self.assertEqual(nma_from_mat.size, 3)
        np.testing.assert_allclose(
            nma_from_mat.solve_exact().eigenvalues,
            self.nma_ring.solve_exact().eigenvalues,
        )

        # Weighted springs
        nma_weighted = NormalModeAnalyzer([0], [1], weights=[2.5], num_nodes=2)
        evals_w = nma_weighted.solve_exact().eigenvalues
        np.testing.assert_allclose(evals_w, [0.0, 5.0], atol=1e-9)

        # from_universe factory
        u = Universe(10.0, 10.0, 10.0)
        u.add_atoms(
            [1, 2, 3],
            [1, 1, 1],
            [0.0, 1.0, 2.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0, 0, 0],
            [0, 0, 0],
            [0, 0, 0],
        )
        u.add_bonds([1, 2], [2, 3])
        nma_u = NormalModeAnalyzer.from_universe(u)
        self.assertEqual(nma_u.size, 3)
        self.assertEqual(nma_u.num_connected_components, 1)
        self.assertEqual(nma_u.solve_exact().num_zero_modes, 1)

        # Non-square matrix raises
        with self.assertRaises(ValueError):
            NormalModeAnalyzer.from_matrix(sparse.csc_matrix((2, 3)))

    def test_solvers_and_eigenvalues(self):
        solvers = [
            NormalModeSolver.AUTO,
            NormalModeSolver.DENSE_LAPACK,
            NormalModeSolver.DENSE_EIGEN,
            NormalModeSolver.SPARSE_SLICING,
        ]
        for solver in solvers:
            with self.subTest(solver=solver):
                spec = self.nma_ring.solve_exact(
                    solver=solver, decompose_components=False
                )
                self.assertTrue(spec.is_complete)
                self.assertIsNone(spec.eigenvectors)
                evals = spec.eigenvalues
                self.assertEqual(len(evals), 3)
                self.assertEqual(len(spec), 3)
                self.assertAlmostEqual(evals[0], 0.0, places=5)
                self.assertAlmostEqual(evals[1], 3.0, places=3)
                self.assertAlmostEqual(evals[2], 3.0, places=3)

    def test_auto_solver_eigenvectors_and_sparse_modes(self):
        spec = self.nma_ring.solve_exact(
            solver=NormalModeSolver.AUTO, compute_eigenvectors=True
        )
        evecs = spec.eigenvectors
        self.assertIsNotNone(evecs)
        self.assertEqual(evecs.shape, (3, 3))
        np.testing.assert_allclose(evecs.T @ evecs, np.eye(3), atol=1e-8)

        # Partial spectrum via num_modes
        sparse_spec = self.nma_net.solve_exact(num_modes=4)
        self.assertFalse(sparse_spec.is_complete)
        self.assertEqual(sparse_spec.num_modes, 4)

    def test_invalid_solver_argument(self):
        with self.assertRaises(TypeError):
            self.nma_ring.solve_exact(solver="nonexistent_solver")
        with self.assertRaises(TypeError):
            self.nma_ring.solve_exact(solver=12345)
        with self.assertRaises(TypeError):
            self.nma_ring.solve_exact(solver=None)

    def test_component_decomposition(self):
        spec_decomp = self.nma_net.solve_exact(decompose_components=True)
        spec_dense = self.nma_net.solve_exact(
            solver=NormalModeSolver.DENSE_LAPACK, decompose_components=False
        )
        np.testing.assert_allclose(
            spec_decomp.eigenvalues, spec_dense.eigenvalues, atol=1e-5
        )
        self.assertEqual(spec_decomp.num_zero_modes, 2)

    def test_spectrum_direct_construction_and_observables(self):
        spec = self.nma_ring.solve_exact()
        omega = np.array([0.1, 1.0, 10.0])
        g_prime = spec.storage_modulus(omega)
        g_double_prime = spec.loss_modulus(omega)
        gp_pair, gpp_pair = spec.moduli(omega)
        np.testing.assert_allclose(gp_pair, g_prime)
        np.testing.assert_allclose(gpp_pair, g_double_prime)
        self.assertEqual(len(g_prime), 3)
        self.assertEqual(len(g_double_prime), 3)
        self.assertTrue(g_prime[0] <= g_prime[1] <= g_prime[2])

        t = np.array([0.0, 1.0, 5.0])
        gt = spec.stress_autocorrelation(t)
        self.assertEqual(len(gt), 3)
        self.assertTrue(gt[0] >= gt[1] >= gt[2])

        # Direct construction from external solver eigenvalues
        ext_spec = NormalModeSpectrum(spec.eigenvalues)
        np.testing.assert_allclose(ext_spec.storage_modulus(omega), g_prime)
        np.testing.assert_allclose(ext_spec.weights, np.ones(3))

    def test_kpm_methods(self):
        moments = self.nma_net.chebyshev_moments(
            KPMConfig(num_moments=64, num_random_vectors=10)
        )
        self.assertEqual(len(moments), 64)
        self.assertAlmostEqual(moments[0], 1.0, delta=0.2)

        grid = np.linspace(0.5, 4.0, 10)
        dos = self.nma_net.density_of_states(
            grid, KPMConfig(num_moments=64, num_random_vectors=10)
        )
        self.assertEqual(len(dos), 10)
        self.assertTrue(np.all(dos >= 0.0))

        kpm_spec = self.nma_net.solve_approx(
            KPMConfig(
                num_moments=128,
                num_random_vectors=15,
                num_quadrature_points=256,
                backend=ComputeBackend.CPU,
            )
        )
        self.assertFalse(kpm_spec.is_complete)

        omega = np.logspace(-1, 1, 5)
        g_prime_kpm, g_double_prime_kpm = kpm_spec.moduli(omega)
        self.assertEqual(len(g_prime_kpm), 5)
        self.assertEqual(len(g_double_prime_kpm), 5)
        self.assertTrue(np.all(np.isfinite(g_prime_kpm)))
        self.assertTrue(np.all(np.isfinite(g_double_prime_kpm)))

        t = np.array([0.0, 0.5, 2.0])
        gt_kpm = kpm_spec.stress_autocorrelation(t)
        self.assertEqual(len(gt_kpm), 3)
        self.assertTrue(gt_kpm[0] >= gt_kpm[1] >= gt_kpm[2])

    def test_approx_spectral_methods(self):
        n = 120
        from_nodes = list(range(n - 1)) + list(range(0, 100, 10))
        to_nodes = list(range(1, n)) + list(range(20, 120, 10))
        nma = NormalModeAnalyzer(from_nodes, to_nodes, num_nodes=n + 2)
        exact_spec = nma.solve_exact()

        omega = np.logspace(-4, 2, 10)
        gp_ex, gpp_ex = exact_spec.moduli(omega)
        t = np.array([0.0, 0.5, 2.0])
        gt_ex = exact_spec.stress_autocorrelation(t)

        for cfg in (
            SLQConfig(num_steps=120, num_random_vectors=30),
            HybridConfig(num_steps=120, num_random_vectors=30, num_exact_low_modes=30),
            None,
        ):
            spec = nma.solve_approx(cfg)
            gp, gpp = spec.moduli(omega)
            gt = spec.stress_autocorrelation(t)
            self.assertEqual(len(gp), len(omega))
            self.assertEqual(len(gpp), len(omega))
            self.assertTrue(np.all(np.isfinite(gp)))
            self.assertTrue(np.all(np.isfinite(gpp)))
            self.assertTrue(gt[0] >= gt[1] >= gt[2])
            np.testing.assert_allclose(gt[0], gt_ex[0], rtol=0.15)
            np.testing.assert_allclose(gp, gp_ex, rtol=0.25)
            np.testing.assert_allclose(gpp, gpp_ex, rtol=0.25)

        kpm_spec = nma.solve_approx(KPMConfig(num_moments=256, num_random_vectors=20))
        gp_kpm = kpm_spec.storage_modulus(omega)
        self.assertEqual(len(gp_kpm), len(omega))
        self.assertTrue(np.all(np.isfinite(gp_kpm)))

        with self.assertRaises(TypeError):
            nma.solve_approx("SLQ")
        # pybind11-stubgen cannot resolve the class names within a union
        self.assertNotIn(" | ", type(nma).solve_approx.__doc__)

        self.assertIn("backend=ComputeBackend.AUTO", repr(SLQConfig()))
        self.assertIn("backend=ComputeBackend.AUTO", repr(HybridConfig()))
        self.assertIn("backend=ComputeBackend.AUTO", repr(KPMConfig()))
        self.assertFalse(hasattr(ComputeBackend, "CUDA"))
        with self.assertRaises(ValueError):
            nma.chebyshev_moments(KPMConfig(batch_size=0))

    def test_explicit_metal_backend(self):
        try:
            spec = self.nma_net.solve_approx(SLQConfig(backend=ComputeBackend.METAL))
        except ValueError as error:
            self.skipTest(str(error))
        self.assertTrue(np.all(np.isfinite(spec.storage_modulus(np.array([1.0])))))

    def test_impossible_solver_requests(self):
        with self.assertRaises(ValueError):
            self.nma_net.solve_exact(solver=NormalModeSolver.DENSE_EIGEN, num_modes=3)
        try:
            self.nma_net.solve_exact(solver=NormalModeSolver.CUDA)
        except ValueError as error:
            self.assertIn("CUDA", str(error))

    def test_from_universe_with_entanglements(self):
        universe = Universe(10.0, 10.0, 10.0)
        universe.add_atoms(
            [11, 12, 13, 14],
            [1, 1, 1, 1],
            [0.0, 1.0, 2.0, 3.0],
            [0.0] * 4,
            [0.0] * 4,
            [0] * 4,
            [0] * 4,
            [0] * 4,
        )
        universe.add_bonds([11, 13], [12, 14])
        nma = NormalModeAnalyzer.from_universe(universe, entanglements=[(12, 13)])
        self.assertEqual(nma.num_connected_components, 1)
        self.assertEqual(universe.get_nr_of_bonds(), 2)
        with self.assertRaises(ValueError):
            NormalModeAnalyzer.from_universe(universe, entanglements=[(1, 2)])

    def test_config_equality_repr_and_pickle(self):
        for config_type in (SLQConfig, HybridConfig, KPMConfig):
            with self.subTest(config_type=config_type.__name__):
                config = config_type(seed=7, backend=ComputeBackend.CPU)
                self.assertEqual(config.seed, 7)
                self.assertIn("seed=7", repr(config))
                self.assertNotEqual(config, config_type())
                self.assertEqual(config_type(), config_type())
                self.assertEqual(pickle.loads(pickle.dumps(config)), config)

    @unittest.skipIf(sys.platform == "win32", "needs the resource module")
    def test_hybrid_memory_of_many_small_chains(self):
        import resource

        n_chains, length = 600, 50
        starts = np.arange(n_chains * length).reshape(n_chains, length)
        nma = NormalModeAnalyzer(starts[:, :-1].ravel(), starts[:, 1:].ravel())
        unit = 1 if sys.platform == "darwin" else 1024
        before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * unit
        spec = nma.solve_approx(HybridConfig())
        after = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * unit
        self.assertAlmostEqual(spec.weights.sum(), n_chains * (length - 1))
        # one dense length-N vector per mode would need 7 GB
        self.assertLess(after - before, 1e9)

    def test_weight_scaling_zero_modes(self) -> None:
        from_nodes = [i for i in range(35)] + [i for i in range(0, 35, 5)]
        to_nodes = [(i + 1) % 35 for i in range(35)] + [
            (i + 11) % 35 for i in range(0, 35, 5)
        ]
        # Add a second chain and two isolated nodes -> 4 zero modes
        from_nodes.extend(range(35, 44))
        to_nodes.extend(range(36, 45))
        n_nodes = 47

        unit_spec = NormalModeAnalyzer(
            from_nodes, to_nodes, num_nodes=n_nodes
        ).solve_exact()
        self.assertEqual(unit_spec.num_zero_modes, 4)

        for scale in (1e-8, 1e4, 1e6):
            with self.subTest(scale=scale):
                nma = NormalModeAnalyzer(
                    from_nodes,
                    to_nodes,
                    weights=[scale] * len(from_nodes),
                    num_nodes=n_nodes,
                )
                for solver in (
                    NormalModeSolver.AUTO,
                    NormalModeSolver.DENSE_LAPACK,
                    NormalModeSolver.SPARSE_SLICING,
                ):
                    spec = nma.solve_exact(solver=solver, decompose_components=False)
                    self.assertEqual(spec.num_zero_modes, 4)
                    np.testing.assert_allclose(
                        spec.storage_modulus(np.array([1e-6 * scale])),
                        unit_spec.storage_modulus(np.array([1e-6])),
                        rtol=1e-4,
                    )
                    if scale >= 1e4:
                        self.assertLess(
                            float(spec.storage_modulus(np.array([1e-6]))[0]), 1e-10
                        )

        # Direct NormalModeSpectrum construction supports explicit zero_tolerance
        evals = np.array([1e-10, 1e6])
        spec_auto = NormalModeSpectrum(evals)
        self.assertEqual(spec_auto.num_zero_modes, 1)
        spec_strict = NormalModeSpectrum(evals, zero_tolerance=1e-12)
        self.assertEqual(spec_strict.num_zero_modes, 0)

    def test_negative_eigenvalues(self) -> None:
        n_star_arms, arm_len = 8, 4
        n_star = 1 + n_star_arms * arm_len
        from_nodes = []
        to_nodes = []
        node = 1
        for _ in range(n_star_arms):
            from_nodes.append(0)
            to_nodes.append(node)
            for _ in range(arm_len - 1):
                from_nodes.append(node)
                to_nodes.append(node + 1)
                node += 1
            node += 1
        # Add an unshifted 10-node chain so an exact 0 mode sits inside the spectrum
        from_nodes.extend(range(n_star, n_star + 9))
        to_nodes.extend(range(n_star + 1, n_star + 10))
        n_total = n_star + 10

        mat = NormalModeAnalyzer(from_nodes, to_nodes, num_nodes=n_total).matrix.tolil()
        for i in range(n_star):
            mat[i, i] -= 0.5
        nma = NormalModeAnalyzer.from_matrix(mat.tocsc())

        ref = nma.solve_exact(
            solver=NormalModeSolver.DENSE_EIGEN, decompose_components=False
        ).eigenvalues
        self.assertGreater(int(np.sum(ref < -1e-6)), 5)

        for solver in (NormalModeSolver.AUTO, NormalModeSolver.SPARSE_SLICING):
            actual = nma.solve_exact(
                solver=solver, decompose_components=False
            ).eigenvalues
            np.testing.assert_allclose(actual, ref, atol=1e-7)

        partial = nma.solve_exact(
            solver=NormalModeSolver.AUTO, decompose_components=False, num_modes=12
        )
        np.testing.assert_allclose(partial.eigenvalues, ref[:12], atol=1e-7)

    def test_solve_approx_default_uses_hybrid_large_system(self) -> None:
        doc = type(self.nma_ring).solve_approx.__doc__
        self.assertIsNotNone(doc)
        self.assertIn("HybridConfig()", doc)

        n_chains, length = 35, 1000
        starts = np.arange(n_chains * length).reshape(n_chains, length)
        nma = NormalModeAnalyzer(starts[:, :-1].ravel(), starts[:, 1:].ravel())
        spec = nma.solve_approx()
        self.assertAlmostEqual(float(spec.weights.sum()), n_chains * (length - 1))

        omega = np.array([1e-7])
        gp, gpp = spec.moduli(omega)
        modes = np.arange(1, length, dtype=np.float64)
        lambdas = 4.0 * np.sin(modes * np.pi / (2.0 * length)) ** 2
        x = omega[0] / (2.0 * lambdas)
        x2 = x * x
        expected_gp = float(n_chains * np.sum(x2 / (1.0 + x2)))
        expected_gpp = float(n_chains * np.sum(x / (1.0 + x2)))
        np.testing.assert_allclose(gp[0], expected_gp, rtol=1e-6)
        np.testing.assert_allclose(gpp[0], expected_gpp, rtol=1e-6)

    def test_serialization(self):
        spec = self.nma_ring.solve_exact(compute_eigenvectors=True)
        unpickled_nma = pickle.loads(pickle.dumps(self.nma_ring))
        self.assertEqual(unpickled_nma.size, self.nma_ring.size)

        unpickled_spec = pickle.loads(pickle.dumps(spec))
        np.testing.assert_array_equal(spec.eigenvalues, unpickled_spec.eigenvalues)
        np.testing.assert_array_equal(spec.weights, unpickled_spec.weights)
        np.testing.assert_array_equal(spec.eigenvectors, unpickled_spec.eigenvectors)
        self.assertEqual(spec.is_complete, unpickled_spec.is_complete)


if __name__ == "__main__":
    unittest.main()
