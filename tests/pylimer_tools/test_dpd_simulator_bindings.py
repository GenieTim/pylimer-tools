"""Tests for DPDSimulator Python bindings."""

from __future__ import annotations

import os
import tempfile
import unittest

import numpy as np

from pylimer_tools_cpp import (
    DPDBackend,
    DPDSimulator,
    PairVirialContribution,
    SlipSpringCollapseHandling,
    Universe,
)


class TestDPDSimulatorBindings(unittest.TestCase):
    """Verify DPDSimulator pybind11 methods, PBC flags, slip-spring MC, and restart I/O."""

    def test_dpd_bindings_pbc_mc_and_restart(self) -> None:
        u = Universe(10.0, 10.0, 10.0)
        u.add_atoms(
            [1, 2, 3, 4],
            [1, 1, 1, 1],
            [9.6, 0.4, 9.6, 0.4],
            [1.0, 1.0, 2.0, 2.0],
            [1.0, 1.0, 1.0, 1.0],
            [0, 0, 0, 0],
            [0, 0, 0, 0],
            [0, 0, 0, 0],
        )
        u.add_bonds([1, 3], [2, 4])

        sim = DPDSimulator(
            u,
            crosslinker_type=2,
            slipspring_bond_type=7,
            seed="py_dpd_seed",
            assume_box_large_enough=False,
        )
        self.assertFalse(sim.assumes_box_large_enough())
        sim.config_assume_box_large_enough(True)
        self.assertTrue(sim.assumes_box_large_enough())
        sim.assume_box_large_enough(False)
        self.assertFalse(sim.assumes_box_large_enough())

        sim.config_sigma(3.0)
        sim.config_gamma(2.25)
        self.assertAlmostEqual(sim.get_sigma(), 3.0)
        self.assertAlmostEqual(sim.get_dpd_gamma(), 2.25)
        self.assertAlmostEqual(sim.get_target_kbt(), 2.0)

        sim.config_slipspring_low_cutoff(0.5)
        sim.config_slipspring_high_cutoff(2.5)
        created = sim.create_slip_springs(2)
        self.assertEqual(created, 2)
        self.assertEqual(sim.get_nr_of_slip_springs(), 2)

        u_out = sim.get_universe(with_slipsprings=True)
        edges = u_out.get_edges()
        self.assertEqual(edges["edge_type"][-1], 7)

        shifts = sim.shift_slip_springs(1.5)
        relocs = sim.relocate_slip_springs(1.5)
        self.assertGreaterEqual(shifts, 0)
        self.assertGreaterEqual(relocs, 0)
        sim.validate_state()

        sim.config_num_steps_dpd(2)
        sim.config_num_steps_mc(2)
        sim.run_simulation(n_steps=4, dt=0.05, with_MC=True)
        self.assertEqual(len(sim.get_velocities()), 12)
        self.assertGreaterEqual(sim.get_num_shifts(), 0)
        self.assertGreaterEqual(sim.get_num_relocations(), 0)
        sim.validate_state()

        if hasattr(sim, "write_restart_file"):
            with tempfile.TemporaryDirectory() as tmpdir:
                restart_path = os.path.join(tmpdir, "dpd_restart.bin")
                sim.write_restart_file(restart_path)
                self.assertTrue(os.path.exists(restart_path))
                sim_restored = DPDSimulator.read_restart_file(restart_path)
                np.testing.assert_allclose(
                    sim_restored.get_coordinates(), sim.get_coordinates()
                )
                sim_restored.validate_state()

    def test_dpd_reference_paper_options(self) -> None:
        """Options needed for the procedures in docs/dpd_reference_procedures.rst."""
        u = Universe(10.0, 10.0, 10.0)
        u.add_atoms(
            [1, 2, 3],
            [1, 1, 2],
            [1.0, 2.5, 1.0],
            [1.0, 1.0, 1.5],
            [1.0, 1.0, 1.0],
            [0, 0, 0],
            [0, 0, 0],
            [0, 0, 0],
        )
        u.add_bonds([1], [2])
        sim = DPDSimulator(u, crosslinker_type=99, seed="py_paper_options")
        sim.config_sigma(0.0)

        sim.config_bond_rest_length(1.0)
        self.assertAlmostEqual(sim.get_bond_rest_length(), 1.0)
        with self.assertRaises(ValueError):
            sim.config_bond_rest_length(-0.5)

        sim.config_a(25.0)
        sim.config_pair_a(2, 1, 40.0)
        self.assertAlmostEqual(sim.get_a(), 25.0)
        self.assertAlmostEqual(sim.get_pair_a(1, 2), 40.0)
        self.assertAlmostEqual(sim.get_pair_a(1, 1), 25.0)
        sim.clear_pair_a()
        self.assertAlmostEqual(sim.get_pair_a(1, 2), 25.0)

        sim.config_slip_spring_collapse_handling(SlipSpringCollapseHandling.REJECT)
        self.assertEqual(
            sim.get_slip_spring_collapse_handling(), SlipSpringCollapseHandling.REJECT
        )
        sim.config_pair_virial_contribution(PairVirialContribution.CONSERVATIVE_ONLY)
        self.assertEqual(
            sim.get_pair_virial_contribution(), PairVirialContribution.CONSERVATIVE_ONLY
        )

        sim.config_bond_formation(
            1, {1: 2, 2: 1}, 1.2, 1, 2, 1, allow_intramolecular=False
        )
        sim.run_simulation(n_steps=1)
        self.assertEqual(sim.get_nr_of_bonds_to_form(), 0)
        sim.validate_state()

    def test_dpd_timestep_preservation_and_validation(self) -> None:
        u = Universe(8.0, 8.0, 8.0)
        u.add_atoms(
            [1, 2],
            [1, 1],
            [1.0, 2.0],
            [1.0, 1.0],
            [1.0, 1.0],
            [0, 0],
            [0, 0],
            [0, 0],
        )
        u.add_bonds([1], [2])

        sim = DPDSimulator(u, crosslinker_type=2, seed="py_dpd_dt_seed")
        sim.config_time_step(0.02)
        sim.run_simulation(n_steps=3)
        self.assertAlmostEqual(sim.get_current_time(), 0.06, places=12)

        for bad_dt in (0.0, -0.01, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                sim.config_time_step(bad_dt)
            with self.assertRaises(ValueError):
                sim.run_simulation(n_steps=1, dt=bad_dt)

        for bad_steps in (0, -2):
            with self.assertRaises(ValueError):
                sim.config_num_steps_dpd(bad_steps)
        with self.assertRaises(ValueError):
            sim.config_num_steps_mc(-1)

        u_exported = sim.get_universe()
        exported_atoms = u_exported.get_atoms()
        self.assertEqual(len(exported_atoms), 2)
        for v_prop in ("vx", "vy", "vz"):
            self.assertTrue(np.isfinite(exported_atoms[0].get_property(v_prop)))

    def test_dpd_backend_selection_and_metal_simulation(self) -> None:
        self.assertIsInstance(DPDSimulator.is_metal_available(), bool)

        u_small = Universe(6.0, 6.0, 6.0)
        u_small.add_atoms(
            [1, 2, 3, 4],
            [1, 1, 1, 1],
            [1.0, 1.8, 2.6, 3.4],
            [1.0, 1.0, 1.0, 1.0],
            [1.0, 1.0, 1.0, 1.0],
            [0, 0, 0, 0],
            [0, 0, 0, 0],
            [0, 0, 0, 0],
        )
        u_small.add_bonds([1, 2, 3], [2, 3, 4])

        sim_small = DPDSimulator(u_small, crosslinker_type=2, seed="py_metal_small")
        self.assertEqual(sim_small.get_backend(), DPDBackend.CPU)
        self.assertEqual(sim_small.get_effective_backend(), DPDBackend.CPU)

        sim_small.config_backend(DPDBackend.AUTO)
        self.assertEqual(sim_small.get_backend(), DPDBackend.AUTO)
        self.assertEqual(sim_small.get_effective_backend(), DPDBackend.CPU)

        # Build a 1000-atom universe to test the AUTO Metal threshold
        n_large = 1000
        u_large = Universe(10.0, 10.0, 10.0)
        ids = list(range(1, n_large + 1))
        types = [1] * n_large
        xs = [float(i % 10) + 0.5 for i in range(n_large)]
        ys = [float((i // 10) % 10) + 0.5 for i in range(n_large)]
        zs = [float((i // 100) % 10) + 0.5 for i in range(n_large)]
        zeros = [0] * n_large
        u_large.add_atoms(ids, types, xs, ys, zs, zeros, zeros, zeros)
        u_large.add_bonds(ids[:-1], ids[1:])
        sim_large = DPDSimulator(u_large, crosslinker_type=2, seed="py_metal_auto")
        sim_large.config_backend(DPDBackend.AUTO)
        self.assertEqual(sim_large.get_backend(), DPDBackend.AUTO)

        if DPDSimulator.is_metal_available():
            self.assertEqual(sim_large.get_effective_backend(), DPDBackend.METAL)

            sim_small.config_backend(DPDBackend.METAL)
            self.assertEqual(sim_small.get_backend(), DPDBackend.METAL)
            self.assertEqual(sim_small.get_effective_backend(), DPDBackend.METAL)

            sim_small.config_a(25.0)
            sim_small.config_sigma(3.0)
            sim_small.config_spring_constant(2.0)
            sim_small.reset_metal_profile_timings()
            sim_small.run_simulation(n_steps=10, dt=0.06, with_MC=False)
            sim_small.validate_state()

            coords = sim_small.get_coordinates()
            vels = sim_small.get_velocities()
            self.assertEqual(len(coords), 12)
            self.assertEqual(len(vels), 12)
            self.assertTrue(np.all(np.isfinite(coords)))
            self.assertTrue(np.all(np.isfinite(vels)))
            self.assertTrue(np.isfinite(sim_small.get_temperature()))
            self.assertTrue(np.all(np.isfinite(sim_small.get_stress_tensor())))
            self.assertGreater(sim_small.get_metal_gpu_kernel_ms(), 0.0)
            self.assertGreater(sim_small.get_metal_host_sync_ms(), 0.0)
        else:
            self.assertEqual(sim_large.get_effective_backend(), DPDBackend.CPU)
            with self.assertRaises(RuntimeError):
                sim_small.config_backend(DPDBackend.METAL)


if __name__ == "__main__":
    unittest.main()
