"""Tests for DPDSimulator Python bindings."""

from __future__ import annotations

import ctypes
import os
import pickle
import signal
import subprocess
import sys
import tempfile
import threading
import time
import unittest

import numpy as np

from pylimer_tools_cpp import (
    Box,
    DPDBackend,
    DPDIntegrator,
    DPDSimulator,
    PairVirialContribution,
    RandomForceDistribution,
    SlipSpringCollapseHandling,
    SlipSpringCrosslinkHandling,
    SlipSpringEnsemble,
    SlipSpringRedundancyHandling,
    SlipSpringRelocationAcceptance,
    Universe,
    VerletSkinMode,
)


def _build_fluid(nr_of_dimers: int, box_length: float) -> Universe:
    """Build a universe of randomly placed dimers."""
    rng = np.random.default_rng(12)
    starts = rng.uniform(0.0, box_length, (nr_of_dimers, 3))
    positions = np.stack([starts, starts + rng.normal(0.0, 0.4, starts.shape)], axis=1)
    x, y, z = (positions.reshape(-1, 3) % box_length).T.tolist()
    nr_of_atoms = 2 * nr_of_dimers
    zeros = [0] * nr_of_atoms
    universe = Universe(box_length, box_length, box_length)
    universe.add_atoms(
        list(range(1, nr_of_atoms + 1)), [1] * nr_of_atoms, x, y, z, zeros, zeros, zeros
    )
    universe.add_bonds(
        list(range(1, nr_of_atoms, 2)), list(range(2, nr_of_atoms + 1, 2))
    )
    return universe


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
        sim.config_assume_box_large_enough(False)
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
            1,
            {1: 2, 2: 1},
            bond_formation_dist=1.2,
            attempt_bond_formation_every=1,
            atom_type_form_from=2,
            atom_type_form_to=1,
            allow_intramolecular=False,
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

    def test_run_simulation_releases_the_gil(self) -> None:
        sim = DPDSimulator(_build_fluid(1500, 10.0), seed="py_gil")
        finished = threading.Event()

        def run() -> None:
            sim.run_simulation(n_steps=300)
            finished.set()

        thread = threading.Thread(target=run)
        thread.start()
        iterations = 0
        while not finished.is_set():
            iterations += 1
            time.sleep(0.001)
        thread.join()
        self.assertEqual(sim.get_current_timestep(), 300)
        # with the GIL held, this thread could only run before and after
        self.assertGreater(iterations, 5)

    @unittest.skipUnless(hasattr(signal, "setitimer"), "requires POSIX timers")
    def test_run_simulation_can_be_interrupted(self) -> None:
        class InterruptedRunError(Exception):
            pass

        def interrupt(signum: int, frame: object) -> None:
            raise InterruptedRunError()

        backends = [DPDBackend.CPU]
        if DPDSimulator.is_metal_available():
            backends.append(DPDBackend.METAL)
        for backend in backends:
            with self.subTest(backend=backend):
                sim = DPDSimulator(_build_fluid(500, 7.0), seed="py_interrupt")
                sim.config_backend(backend)
                previous_handler = signal.signal(signal.SIGALRM, interrupt)
                try:
                    signal.setitimer(signal.ITIMER_REAL, 0.2)
                    with self.assertRaises(InterruptedRunError):
                        sim.run_simulation(n_steps=100_000_000)
                finally:
                    signal.setitimer(signal.ITIMER_REAL, 0.0)
                    signal.signal(signal.SIGALRM, previous_handler)
                steps_done = sim.get_current_timestep()
                self.assertGreater(steps_done, 0)
                sim.validate_state()
                sim.run_simulation(n_steps=2)
                self.assertEqual(sim.get_current_timestep(), steps_done + 2)

    def test_run_simulation_is_silent_by_default(self) -> None:
        script = (
            "from pylimer_tools_cpp import DPDSimulator, Universe\n"
            "u = Universe(5.0, 5.0, 5.0)\n"
            "u.add_atoms([1, 2], [1, 1], [1.0, 1.5], [1.0, 1.0], [1.0, 1.0], "
            "[0, 0], [0, 0], [0, 0])\n"
            "sim = DPDSimulator(u, seed='silent')\n"
            "sim.run_simulation(3)\n"
            "print('--')\n"
            "sim.config_print_timings()\n"
            "sim.run_simulation(3)\n"
        )
        result = subprocess.run(
            [sys.executable, "-c", script], capture_output=True, text=True, check=True
        )
        # the C++ and the Python stream are buffered separately
        self.assertEqual(result.stdout.count("Pair-Forces"), 1)

    @unittest.skipIf(
        ctypes.sizeof(ctypes.c_long) < 8, "long int has 32 bits, e.g. on Windows"
    )
    def test_step_counts_beyond_32_bit(self) -> None:
        sim = DPDSimulator(_build_fluid(2, 5.0), seed="py_64_bit")
        sim.config_num_steps_dpd(2**33)
        self.assertEqual(sim.get_nr_of_steps_dpd(), 2**33)
        # the value must arrive as is, i.e., be rejected for its sign
        with self.assertRaises(ValueError):
            sim.run_simulation(n_steps=-(2**33))

    @unittest.skipUnless(
        hasattr(DPDSimulator, "write_restart_file"), "requires serialization"
    )
    def test_pickle_round_trip(self) -> None:
        sim = DPDSimulator(_build_fluid(200, 6.0), seed="py_pickle")
        sim.set_num_omp_threads(1)
        sim.create_slip_springs(20)
        sim.config_num_steps_dpd(5)
        sim.config_num_steps_mc(3)
        sim.run_simulation(7, with_MC=True)
        restored = pickle.loads(pickle.dumps(sim))
        restored.validate_state()
        self.assertEqual(restored.get_current_timestep(), 7)
        for simulator in (sim, restored):
            simulator.run_simulation(10, with_MC=True)
        np.testing.assert_array_equal(restored.get_coordinates(), sim.get_coordinates())

    def test_previously_unbound_methods(self) -> None:
        sim = DPDSimulator(_build_fluid(50, 5.0), seed="py_bindings")
        sim.set_num_omp_threads(1)
        self.assertEqual(sim.get_num_omp_threads(), 1)
        with self.assertRaises(ValueError):
            sim.set_num_omp_threads(0)

        coordinates = np.array(sim.get_coordinates())
        sim.deform_box_immediately(Box(10.0, 5.0, 2.5))
        self.assertAlmostEqual(sim.get_volume(), 125.0)
        np.testing.assert_allclose(sim.get_coordinates()[::3], 2.0 * coordinates[::3])

        sim.config_time_step(0.01)
        automatic_skin = sim.get_verlet_skin()
        sim.config_verlet_skin(0.1)
        self.assertEqual(sim.get_verlet_skin_mode(), VerletSkinMode.FIXED)
        sim.config_verlet_skin_mode(VerletSkinMode.AUTO)
        self.assertEqual(sim.get_verlet_skin(), automatic_skin)

        sim.config_slip_spring_relocation_acceptance(
            SlipSpringRelocationAcceptance.METROPOLIS
        )
        self.assertEqual(
            sim.get_slip_spring_relocation_acceptance(),
            SlipSpringRelocationAcceptance.METROPOLIS,
        )

        trajectories = []
        for _ in range(2):
            simulator = DPDSimulator(_build_fluid(50, 5.0), seed="")
            simulator.set_num_omp_threads(1)
            simulator.reseed_randomness("the same")
            simulator.refresh_current_state()
            simulator.run_simulation(3)
            trajectories.append(np.array(simulator.get_coordinates()))
        np.testing.assert_array_equal(trajectories[0], trajectories[1])

    def test_reference_paper_options(self) -> None:
        sim = DPDSimulator(_build_fluid(100, 6.0), crosslinker_type=99, seed="papers")
        options = [
            ("integrator", DPDIntegrator.DPD_VV),
            ("random_force_distribution", RandomForceDistribution.GAUSSIAN),
            ("slip_spring_ensemble", SlipSpringEnsemble.GRAND_CANONICAL),
            (
                "slip_spring_redundancy_handling",
                SlipSpringRedundancyHandling.FULL_FORCE,
            ),
            (
                "slip_spring_crosslink_handling",
                SlipSpringCrosslinkHandling.EXCLUDE_CROSSLINKED_BEADS,
            ),
            ("slip_spring_fugacity", 0.05),
            ("slip_spring_hop_probability", 0.1),
        ]
        for name, value in options:
            getattr(sim, f"config_{name}")(value)
            self.assertEqual(getattr(sim, f"get_{name}")(), value)
        self.assertEqual(sim.get_nr_of_slip_springs(), 0)
        sim.run_slip_spring_kinetics(num_steps=100, kbt=1.0)
        self.assertGreater(sim.get_nr_of_slip_springs(), 0)
        sim.config_num_steps_dpd(1)
        sim.config_num_steps_mc(1)
        sim.run_simulation(20, with_MC=True)
        sim.validate_state()

        restored = pickle.loads(pickle.dumps(sim))
        for name, value in options:
            self.assertEqual(getattr(restored, f"get_{name}")(), value)
        self.assertEqual(
            restored.get_nr_of_slip_springs(), sim.get_nr_of_slip_springs()
        )

    def test_invalid_configuration(self) -> None:
        sim = DPDSimulator(_build_fluid(5, 5.0), seed="py_invalid")
        with self.assertRaises(ValueError):
            sim.start_measuring_msd_for_atoms([])
        with self.assertRaises(ValueError):
            sim.config_lambda(float("nan"))
        with self.assertRaises(ValueError):
            sim.config_spring_constant(-1.0)
        with self.assertRaises(ValueError):
            sim.config_slip_spring_hop_probability(0.5)
        sim.config_bond_formation(0, {})
        self.assertEqual(sim.get_nr_of_bonds_to_form(), 0)


if __name__ == "__main__":
    unittest.main()
