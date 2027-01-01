"""Regression tests covering audit fixes across bindings, physics, and Python I/O."""

from __future__ import annotations

import os
import pickle
import tempfile
import unittest
from pathlib import Path

import numpy as np

from click.testing import CliRunner

from pylimer_tools.displace_randomly import cli as displace_cli
from pylimer_tools.io.extract_thermo_data import read_one_group
from pylimer_tools.io.polymer_data import PolymerDataFrame
from pylimer_tools.io.read_lammps_output_file import read_data_file, read_dump_file
from pylimer_tools.io.read_pylimer_tools_output_file import read_avg_file
from pylimer_tools.io.unit_styles import UnitStyleFactory, UnitStyleType
from pylimer_tools_cpp import (
    AtomPairEntanglements,
    AtomStyle,
    Box,
    CrosslinkerUniverse,
    DPDSimulator,
    HookeanForceEvaluator,
    HybridConfig,
    KPMConfig,
    LinearSystemMEHPSolver,
    LoopEntanglementResult,
    MEHPForceEvaluator,
    MEHPLinearSolverConfig,
    MEHPNetwork,
    MEHPNonlinearSolverConfig,
    MEHPSimulator,
    MEHPSlipLinkSolverConfig,
    MEHPSolveResult,
    NonGaussianSpringForceEvaluator,
    NonlinearOptimizationSolver,
    OutputConfiguration,
    SLQConfig,
    SlipLinkRelaxationSolver,
    StrandPairEntanglements,
    Universe,
    UniverseSequence,
)


class _LargeCustomSpringEvaluator(MEHPForceEvaluator):
    """Overrides only per-spring energy/force to verify no GIL deadlock on >8192 springs."""

    def __init__(self, kappa: float = 1.0) -> None:
        super().__init__()
        self.kappa = kappa

    def get_kappa(self) -> float:
        return self.kappa

    def evaluate_spring_energy(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> float:
        return float(0.5 * self.kappa * np.dot(spring_vec, spring_vec) / contour_length)

    def evaluate_spring_force(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> np.ndarray:
        return (self.kappa / contour_length) * np.asarray(spring_vec, dtype=np.float64)


class _RaisingSpringEvaluator(MEHPForceEvaluator):
    def get_kappa(self) -> float:
        return 1.0

    def evaluate_spring_energy(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> float:
        raise ValueError("custom spring failure")

    def evaluate_spring_force(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> np.ndarray:
        raise ValueError("custom spring failure")


def _make_large_spring_network(nr_springs: int = 8300) -> MEHPNetwork:
    """Build a CrosslinkerUniverse with > 8192 independent network strands."""
    nr_xlinks = 2
    box = Box(20.0, 20.0, 20.0)
    cu = CrosslinkerUniverse()
    cu.xlink_types = np.array([2, 2], dtype=np.int32)
    cu.xlink_x = np.array([1.0, 11.0], dtype=np.float64)
    cu.xlink_y = np.array([2.0, 2.0], dtype=np.float64)
    cu.xlink_z = np.array([3.0, 3.0], dtype=np.float64)
    cu.xlink_chain_id = np.array([1, 1], dtype=np.int32)
    cu.strand_from = np.zeros(nr_springs, dtype=np.int64)
    cu.strand_to = np.ones(nr_springs, dtype=np.int64)
    cu.beads_in_strand = np.full(nr_springs, 4, dtype=np.int32)
    cu.strand_bead_type = np.ones(nr_springs, dtype=np.int32)
    cu.bead_distance_in_strand = np.full(nr_springs, 1.0, dtype=np.float64)
    cu.mean_squared_bead_distance_in_strand = np.full(nr_springs, 1.0, dtype=np.float64)
    cu.strand_seeds = np.arange(nr_springs, dtype=np.uint64)
    cu.strands_of_xlink = [list(range(nr_springs)), list(range(nr_springs))]
    self_check = len(cu.xlink_types)
    assert self_check == nr_xlinks
    return MEHPNetwork.from_crosslinker_universe(box, cu)


class TestAuditBindingRegressions(unittest.TestCase):
    def test_custom_force_evaluator_no_gil_deadlock_over_8192_springs(self) -> None:
        net = _make_large_spring_network(8300)
        self.assertGreater(net.nr_of_springs, 8192)
        u = np.zeros(3 * net.nr_of_links, dtype=np.float64)
        spring_vecs = net.evaluate_spring_vectors(u)
        ev = _LargeCustomSpringEvaluator(kappa=1.2)
        energy, grad = ev.evaluate_network_energy_and_gradient(
            net, spring_vecs, False, True
        )
        stress = ev.evaluate_stress_tensor(net, spring_vecs, net.vol, False)
        self.assertGreater(energy, 0.0)
        self.assertEqual(grad.shape, (3 * net.nr_of_links,))
        self.assertEqual(stress.shape, (3, 3))

        # the solvers also use evaluations that cannot be overridden
        sim = MEHPSimulator(net, ev)
        reference = MEHPSimulator(net, HookeanForceEvaluator(1.2))
        for simulator in (sim, reference):
            simulator.run(MEHPNonlinearSolverConfig())
        self.assertAlmostEqual(sim.get_energy(), reference.get_energy(), places=6)

    def test_custom_force_evaluator_exception_propagates_cleanly(self) -> None:
        net = _make_large_spring_network(16)
        u = np.zeros(3 * net.nr_of_links, dtype=np.float64)
        spring_vecs = net.evaluate_spring_vectors(u)
        ev = _RaisingSpringEvaluator()
        with self.assertRaisesRegex(ValueError, "custom spring failure"):
            ev.evaluate_network_energy_and_gradient(net, spring_vecs, False, True)
        with self.assertRaisesRegex(ValueError, "custom spring failure"):
            ev.evaluate_stress_tensor(net, spring_vecs, net.vol, False)

    def test_mehp_network_and_simulator_network_return_copies(self) -> None:
        net = _make_large_spring_network(8)
        orig_x0 = float(net.coordinates[0])
        # changing a copy would be lost silently
        with self.assertRaisesRegex(ValueError, "read-only"):
            net.coordinates[0] = orig_x0 + 999.0
        self.assertAlmostEqual(float(net.coordinates[0]), orig_x0)
        volume = net.box.get_volume()
        net.box.apply_deformation_gradient(np.diag([2.0, 1.0, 1.0]))
        self.assertAlmostEqual(net.box.get_volume(), volume)

        sim = MEHPSimulator(net)
        sim_net = sim.network
        sim_net.coordinates = np.zeros_like(sim_net.coordinates)
        self.assertAlmostEqual(float(sim.get_network().coordinates[0]), orig_x0)
        self.assertIn("MEHPNetwork(", repr(net))
        self.assertIn("MEHPSimulator(", repr(sim))

        ent = StrandPairEntanglements()
        ent.x = np.array([1.0, 2.0])
        with self.assertRaisesRegex(ValueError, "read-only"):
            ent.x[0] = -42.0
        self.assertAlmostEqual(float(ent.x[0]), 1.0)

    def test_last_solve_result_is_a_snapshot(self) -> None:
        sim = MEHPSimulator(_make_large_spring_network(8))
        before = sim.last_solve_result
        self.assertEqual(before.nr_of_iterations, 0)
        sim.run(MEHPNonlinearSolverConfig())
        self.assertGreater(sim.last_solve_result.nr_of_iterations, 0)
        self.assertEqual(before.nr_of_iterations, 0)

    def test_crosslinker_universe_arrays(self) -> None:
        cu = CrosslinkerUniverse()
        cu.xlink_types = [2, 1]
        cu.strand_from = np.array([0.0, 1.0])
        cu.strand_to = []
        np.testing.assert_array_equal(cu.strand_from, [0, 1])
        with self.assertRaisesRegex(ValueError, "read-only"):
            cu.xlink_types[0] = 3
        for invalid in ([0.5], [2**40], [[1, 2]]):
            with self.subTest(invalid), self.assertRaises(ValueError):
                cu.xlink_types = invalid
        with self.assertRaises(ValueError):
            cu.strand_seeds = [-1]
        with self.assertRaises((TypeError, ValueError)):
            cu.xlink_x = ["a"]
        np.testing.assert_array_equal(cu.xlink_types, [2, 1])

    def test_keyword_arguments(self) -> None:
        box = Box(10.0, 10.0, 10.0)
        u = Universe(box)
        u.add_atoms([1, 2], [2, 1], *[[1.0, 9.0]] * 3, [0, 1], [0, 0], [0, 0])
        u.add_bonds([1], [2])
        first, second = u.get_atom(1), u.get_atom(2)
        np.testing.assert_allclose(
            second.get_unwrapped_coordinates(box=box), [19.0, 9.0, 9.0]
        )
        np.testing.assert_allclose(
            first.vector_to_unwrapped(to_atom=second, pbc_box=box), [18.0, 8.0, 8.0]
        )
        self.assertEqual(u.get_nr_of_bonds_of_atom(atom_id=1), 1)
        self.assertEqual(u.get_nr_of_bonds_of_vertex(vertex_id=0), 1)
        self.assertFalse(u.has_infinite_strand(crosslinker_type=2))
        with self.assertRaises(TypeError):
            DPDSimulator(u, 2, 9, False)

    def test_evaluator_and_solver_repr(self) -> None:
        self.assertEqual(
            repr(HookeanForceEvaluator(2.0)), "HookeanForceEvaluator(kappa=2)"
        )
        self.assertEqual(
            repr(NonGaussianSpringForceEvaluator(2.0, 1.5)),
            "NonGaussianSpringForceEvaluator(kappa=2, l=1.5)",
        )
        for solver in (
            LinearSystemMEHPSolver(),
            SlipLinkRelaxationSolver(),
            NonlinearOptimizationSolver(),
        ):
            self.assertEqual(
                repr(solver), f"{type(solver).__name__}(config={solver.config!r})"
            )

    def test_iterator_protocol_identity(self) -> None:
        u = Universe(10.0, 10.0, 10.0)
        u.add_atoms(
            [1, 2, 3],
            [1, 1, 1],
            [1.0, 2.0, 3.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0, 0, 0],
            [0, 0, 0],
            [0, 0, 0],
        )
        u.add_bonds([1, 2], [2, 3])
        mol = u.get_molecules(-1)[0]
        it_mol = iter(mol)
        self.assertIs(iter(it_mol), it_mol)
        first = next(it_mol)
        second = next(iter(it_mol))
        self.assertNotEqual(first.get_id(), second.get_id())

        with tempfile.TemporaryDirectory() as tmpdir:
            p1 = Path(tmpdir) / "f1.data"
            p2 = Path(tmpdir) / "f2.data"
            content = (
                "LAMMPS data file\n\n"
                "1 atoms\n1 atom types\n\n"
                "0.0 10.0 xlo xhi\n0.0 10.0 ylo yhi\n0.0 10.0 zlo zhi\n\n"
                "Masses\n\n1 1.0\n\n"
                "Atoms # angle\n\n1 1 1 1.0 2.0 3.0 0 0 0\n"
            )
            p1.write_text(content)
            p2.write_text(content)
            seq = UniverseSequence()
            seq.initialize_from_data_sequence([str(p1), str(p2)])
            it_seq = iter(seq)
            self.assertIs(iter(it_seq), it_seq)
            _ = next(it_seq)
            _ = next(iter(it_seq))
            with self.assertRaises(StopIteration):
                next(it_seq)

    def test_negative_getitem_universe_and_molecule(self) -> None:
        u = Universe(10.0, 10.0, 10.0)
        u.add_atoms(
            [10, 20, 30],
            [1, 1, 1],
            [1.0, 2.0, 3.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0, 0, 0],
            [0, 0, 0],
            [0, 0, 0],
        )
        u.add_bonds([10, 20], [20, 30])
        self.assertEqual(u[-1].get_id(), u[2].get_id())
        self.assertEqual(u[-3].get_id(), u[0].get_id())
        with self.assertRaises(IndexError):
            _ = u[-4]
        with self.assertRaises(IndexError):
            _ = u[3]

        mol = u.get_molecules(-1)[0]
        self.assertEqual(mol[-1].get_id(), mol[2].get_id())
        with self.assertRaises(IndexError):
            _ = mol[-4]
        with self.assertRaises(IndexError):
            _ = mol[3]

    def test_atom_large_id_pickle_precision(self) -> None:
        large_id = (1 << 55) + 1234567
        with tempfile.TemporaryDirectory() as tmpdir:
            p = Path(tmpdir) / "large_id.data"
            p.write_text(
                "LAMMPS data file\n\n"
                "1 atoms\n1 atom types\n\n"
                "0.0 10.0 xlo xhi\n0.0 10.0 ylo yhi\n0.0 10.0 zlo zhi\n\n"
                "Masses\n\n1 1.0\n\n"
                "Atoms # full\n\n"
                f"{large_id} 1 1 0.5 1.0 2.0 3.0 0 1 -1\n"
            )
            u = read_data_file(p, atom_style=AtomStyle.FULL)
            atom = u.get_atom(large_id)
            restored = pickle.loads(pickle.dumps(atom))
            self.assertEqual(restored.get_id(), large_id)
            self.assertEqual(restored.get_type(), 1)
            self.assertAlmostEqual(restored.get_property("charge"), 0.5)

    def test_pickle_and_repr_and_setstate_validation(self) -> None:
        cu = CrosslinkerUniverse()
        cu.xlink_types = np.array([2, 2], dtype=np.int32)
        cu.xlink_x = np.array([0.0, 5.0], dtype=np.float64)
        cu.xlink_y = np.array([0.0, 0.0], dtype=np.float64)
        cu.xlink_z = np.array([0.0, 0.0], dtype=np.float64)
        cu.xlink_chain_id = np.array([1, 1], dtype=np.int32)
        cu.strand_from = np.array([0], dtype=np.int64)
        cu.strand_to = np.array([1], dtype=np.int64)
        cu.beads_in_strand = np.array([3], dtype=np.int32)
        cu.strand_bead_type = np.array([1], dtype=np.int32)
        cu.bead_distance_in_strand = np.array([1.0], dtype=np.float64)
        cu.mean_squared_bead_distance_in_strand = np.array([1.0], dtype=np.float64)
        cu.strand_seeds = np.array([42], dtype=np.uint64)
        cu.strands_of_xlink = [[0], [0]]

        cu_restored = pickle.loads(pickle.dumps(cu))
        np.testing.assert_array_equal(cu_restored.xlink_x, cu.xlink_x)
        np.testing.assert_array_equal(cu_restored.strand_seeds, cu.strand_seeds)
        self.assertIn("CrosslinkerUniverse(", repr(cu))

        for obj in (
            MEHPLinearSolverConfig(),
            MEHPSlipLinkSolverConfig(),
            MEHPNonlinearSolverConfig(),
            MEHPSolveResult(),
            OutputConfiguration(),
            AtomPairEntanglements(),
            StrandPairEntanglements(),
            LoopEntanglementResult(),
        ):
            restored = pickle.loads(pickle.dumps(obj))
            self.assertIn(type(obj).__name__ + "(", repr(restored))
            with self.assertRaises(ValueError):
                type(obj).__new__(type(obj)).__setstate__(())

        for cfg_cls in (SLQConfig, HybridConfig, KPMConfig):
            with self.assertRaises(ValueError):
                cfg_cls.__new__(cfg_cls).__setstate__(())


class TestAuditPythonRegressions(unittest.TestCase):
    def test_nano_unit_style_defaults_and_enum(self) -> None:
        factory = UnitStyleFactory()
        nano = factory.get_unit_style(UnitStyleType.NANO)
        self.assertAlmostEqual(nano.dt.to("nanosecond").magnitude, 0.00045)
        self.assertAlmostEqual(nano.skin.to("nanometer").magnitude, 0.1)
        data = factory.get_everaers_et_al_data()
        self.assertIsNotNone(data)

    def test_extract_thermo_data_scientific_notation_and_short_lines(self) -> None:
        with tempfile.NamedTemporaryFile("w+", suffix=".log", delete=False) as fp:
            fp.write("Step Temp Press\n")
            fp.write("1e5 1.0 0.5\n")
            fp.write("1.2e5 1.1 0.4\n")
            fp.write("-\n")
            fp.write("Loop time of 0.1 on 1 procs\n")
            tmp_path = fp.name
        try:
            with open(tmp_path, "r", encoding="utf-8") as fp:
                buf = read_one_group(
                    fp, header="Step", additional_lines_skip=0, min_line_len=1
                )
            self.assertIsNotNone(buf)
            text = buf.getvalue()
            self.assertIn("1e5, 1.0, 0.5", text)
            self.assertIn("1.2e5, 1.1, 0.4", text)

            # Empty block with additional_lines_skip > 0 must return None
            with tempfile.NamedTemporaryFile("w+", suffix=".log", delete=False) as fp2:
                fp2.write("Step Temp\n")
                fp2.write("WARNING: skip me\n")
                fp2.write("Loop time of 0.0\n")
                tmp_path2 = fp2.name
            try:
                with open(tmp_path2, "r", encoding="utf-8") as fp2:
                    self.assertIsNone(
                        read_one_group(fp2, header="Step", additional_lines_skip=1)
                    )
            finally:
                os.unlink(tmp_path2)
        finally:
            os.unlink(tmp_path)

    def test_read_pylimer_tools_output_file_empty_and_filtered(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            empty_path = Path(tmpdir) / "empty.out"
            empty_path.write_text("")
            df_empty = read_avg_file(str(empty_path))
            self.assertTrue(df_empty.empty)

            nan_path = Path(tmpdir) / "nan.out"
            nan_path.write_text("OutputStep Val1 Val2\n1 nan 2.0\n2 -nan 3.0\n")
            df_nan = read_avg_file(str(nan_path))
            self.assertTrue(df_nan.empty)
            self.assertEqual(list(df_nan.columns), ["OutputStep", "Val1", "Val2"])

    def test_read_data_and_dump_accept_single_atom_style(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            data_path = Path(tmpdir) / "single.data"
            data_path.write_text(
                "LAMMPS data file\n\n"
                "1 atoms\n1 atom types\n\n"
                "0.0 10.0 xlo xhi\n0.0 10.0 ylo yhi\n0.0 10.0 zlo zhi\n\n"
                "Masses\n\n1 1.0\n\n"
                "Atoms # bond\n\n1 1 1 1.0 2.0 3.0 0 0 0\n"
            )
            dump_path = Path(tmpdir) / "single.dump"
            dump_path.write_text(
                "ITEM: TIMESTEP\n0\n"
                "ITEM: NUMBER OF ATOMS\n1\n"
                "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
                "ITEM: ATOMS id type x y z\n1 1 1.0 2.0 3.0\n"
            )
            u_data = read_data_file(data_path, atom_style=AtomStyle.BOND)
            self.assertEqual(u_data.get_nr_of_atoms(), 1)
            seq = read_dump_file(data_path, dump_path, atom_style=AtomStyle.BOND)
            self.assertEqual(seq.get_length(), 1)

    def test_displace_randomly_full_range(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            data_path = Path(tmpdir) / "grid.data"
            n = 500
            atom_lines = [f"{i} 1 1 50.0 50.0 50.0 0 0 0" for i in range(1, n + 1)]
            data_path.write_text(
                "LAMMPS data file\n\n"
                f"{n} atoms\n1 atom types\n\n"
                "0.0 100.0 xlo xhi\n0.0 100.0 ylo yhi\n0.0 100.0 zlo zhi\n\n"
                "Masses\n\n1 1.0\n\n"
                "Atoms # angle\n\n" + "\n".join(atom_lines) + "\n"
            )
            max_disp = 2.0
            runner = CliRunner()
            result = runner.invoke(displace_cli, [str(data_path), str(max_disp)])
            self.assertEqual(result.exit_code, 0, msg=result.output)
            out_path = Path(tmpdir) / "random-displaced-grid.data"
            displaced = read_data_file(out_path, atom_style=AtomStyle.ANGLE)
            deltas = np.array(
                [
                    np.array(displaced.get_atom(i).get_coordinates())
                    - np.array([50.0, 50.0, 50.0])
                    for i in range(1, n + 1)
                ]
            )
            self.assertLessEqual(np.max(np.abs(deltas)), max_disp + 1e-12)
            self.assertGreater(np.max(np.abs(deltas)), 0.75 * max_disp)

    def test_polymer_data_query_and_deterministic_unique(self) -> None:
        df = PolymerDataFrame(
            [{"Name": "PDMS"}, {"Name": "PEO"}, {"Name": "PDMS"}, {"Name": "PB"}],
            columns=["Name"],
        )
        self.assertEqual(df.unique("Name"), ["PB", "PDMS", "PEO"])
        with self.assertRaises(ValueError):
            df.query("Name != PDMS")
        with self.assertRaises(ValueError):
            df.query("Name > 5")


if __name__ == "__main__":
    unittest.main()
