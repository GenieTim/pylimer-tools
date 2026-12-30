"""Tests for UniverseSequence Python bindings and trajectory analysis."""

from pathlib import Path
import tempfile
import unittest

import numpy as np

from pylimer_tools_cpp import (
    TimestepResetPolicy,
    UniverseSequence,
)


def _write_data_file(
    path: Path,
    n_atoms: int,
    box_l: float,
    with_angles_dihedrals: bool = False,
) -> None:
    lines: list[str] = [
        "Test data file",
        f"{n_atoms} atoms",
        f"{max(0, n_atoms - 1)} bonds",
    ]
    if with_angles_dihedrals and n_atoms >= 3:
        lines.append(f"{n_atoms - 2} angles")
    if with_angles_dihedrals and n_atoms >= 4:
        lines.append(f"{n_atoms - 3} dihedrals")
    lines.append("1 atom types")
    if n_atoms > 1:
        lines.append("1 bond types")
    if with_angles_dihedrals and n_atoms >= 3:
        lines.append("1 angle types")
    if with_angles_dihedrals and n_atoms >= 4:
        lines.append("1 dihedral types")
    lines.extend(
        [
            f"0.0 {box_l} xlo xhi",
            f"0.0 {box_l} ylo yhi",
            f"0.0 {box_l} zlo zhi",
            "",
            "Masses",
            "",
            "1 2.0",
            "",
            "Atoms # full",
            "",
        ]
    )
    for i in range(1, n_atoms + 1):
        lines.append(f"{i} 1 1 0.0 {float(i - 1)} 0.0 0.0 0 0 0")
    if n_atoms > 1:
        lines.extend(["", "Bonds", ""])
        for i in range(1, n_atoms):
            lines.append(f"{i} 1 {i} {i + 1}")
    if with_angles_dihedrals and n_atoms >= 3:
        lines.extend(["", "Angles", ""])
        for i in range(1, n_atoms - 1):
            lines.append(f"{i} 1 {i} {i + 1} {i + 2}")
    if with_angles_dihedrals and n_atoms >= 4:
        lines.extend(["", "Dihedrals", ""])
        for i in range(1, n_atoms - 2):
            lines.append(f"{i} 1 {i} {i + 1} {i + 2} {i + 3}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


class TestUniverseSequence(unittest.TestCase):
    def test_indexing_and_slicing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            data_path = tmp_dir / "init.data"
            dump_path = tmp_dir / "traj.lammpstrj"
            _write_data_file(data_path, 2, 20.0)

            frames: list[str] = []
            for f in range(6):
                frames.append(
                    f"ITEM: TIMESTEP\n{f * 10}\n"
                    "ITEM: NUMBER OF ATOMS\n2\n"
                    "ITEM: BOX BOUNDS pp pp pp\n0.0 20.0\n0.0 20.0\n0.0 20.0\n"
                    "ITEM: ATOMS id type x y z ix iy iz\n"
                    f"1 1 0.0 0.0 0.0 0 0 0\n"
                    f"2 1 {1.0 + f} 0.0 0.0 0 0 0\n"
                )
            dump_path.write_text("".join(frames), encoding="utf-8")

            seq = UniverseSequence()
            seq.initialize_from_dump_file(str(data_path), str(dump_path))
            self.assertEqual(len(seq), 6)

            self.assertEqual(seq[-1].get_timestep(), 50)
            self.assertEqual(seq[-6].get_timestep(), 0)

            sliced = seq[1:5:2]
            self.assertIsInstance(sliced, list)
            self.assertEqual([u.get_timestep() for u in sliced], [10, 30])

            reversed_slice = seq[5:1:-2]
            self.assertEqual([u.get_timestep() for u in reversed_slice], [50, 30])

            with self.assertRaises(IndexError):
                _ = seq[6]
            with self.assertRaises(IndexError):
                _ = seq[-7]

    def test_distance_and_vector_numpy_shapes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            data_path = tmp_dir / "init.data"
            dump_path = tmp_dir / "traj.lammpstrj"
            _write_data_file(data_path, 3, 20.0)

            frames: list[str] = []
            for f in range(4):
                frames.append(
                    f"ITEM: TIMESTEP\n{f * 10}\n"
                    "ITEM: NUMBER OF ATOMS\n3\n"
                    "ITEM: BOX BOUNDS pp pp pp\n0.0 20.0\n0.0 20.0\n0.0 20.0\n"
                    "ITEM: ATOMS id type x y z ix iy iz\n"
                    "1 1 0.0 0.0 0.0 0 0 0\n"
                    f"2 1 {3.0 + f} 0.0 0.0 0 0 0\n"
                    f"3 1 0.0 {4.0 + f} 0.0 0 0 0\n"
                )
            dump_path.write_text("".join(frames), encoding="utf-8")

            seq = UniverseSequence()
            seq.initialize_from_dump_file(str(data_path), str(dump_path))

            dists = seq.compute_distance_from_to_atoms([1, 1], [2, 3])
            self.assertIsInstance(dists, np.ndarray)
            self.assertEqual(dists.shape, (4, 2))
            self.assertEqual(dists.dtype, np.float64)
            np.testing.assert_allclose(dists[0], [3.0, 4.0])
            np.testing.assert_allclose(dists[3], [6.0, 7.0])

            vecs = seq.compute_vector_from_to_atoms([1, 1], [2, 3])
            self.assertIsInstance(vecs, np.ndarray)
            self.assertEqual(vecs.shape, (4, 2, 3))
            self.assertEqual(vecs.dtype, np.float64)
            np.testing.assert_allclose(vecs[0, 0], [3.0, 0.0, 0.0])
            np.testing.assert_allclose(vecs[2, 1], [0.0, 6.0, 0.0])

            empty_dists = seq.compute_distance_from_to_atoms([], [])
            self.assertEqual(empty_dists.shape, (4, 0))
            self.assertEqual(empty_dists.dtype, np.float64)

            empty_vecs = seq.compute_vector_from_to_atoms([], [])
            self.assertEqual(empty_vecs.shape, (4, 0, 3))
            self.assertEqual(empty_vecs.dtype, np.float64)

    def test_wrapped_dump_without_image_flags_msd(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            data_path = tmp_dir / "init.data"
            dump_path = tmp_dir / "wrapped.lammpstrj"
            box_l = 10.0
            _write_data_file(data_path, 1, box_l)

            frames: list[str] = []
            for f in range(40):
                x_wrapped = (2.5 * f) % box_l
                frames.append(
                    f"ITEM: TIMESTEP\n{f * 10}\n"
                    "ITEM: NUMBER OF ATOMS\n1\n"
                    f"ITEM: BOX BOUNDS pp pp pp\n0.0 {box_l}\n0.0 {box_l}\n0.0 {box_l}\n"
                    "ITEM: ATOMS id type x y z\n"
                    f"1 1 {x_wrapped} 0.0 0.0\n"
                )
            dump_path.write_text("".join(frames), encoding="utf-8")

            seq = UniverseSequence()
            seq.initialize_from_dump_file(str(data_path), str(dump_path))

            msd_fft = seq.compute_msd_for_atoms(
                [1], nr_of_origins=-1, reduce_memory=False
            )
            msd_stream = seq.compute_msd_for_atoms(
                [1], nr_of_origins=40, reduce_memory=True
            )
            self.assertAlmostEqual(msd_fft[40], 100.0, places=9)
            self.assertAlmostEqual(msd_fft[80], 400.0, places=9)
            self.assertAlmostEqual(msd_stream[40], 100.0, places=9)
            self.assertAlmostEqual(msd_stream[80], 400.0, places=9)

            msd_capped = seq.compute_msd_for_atoms([1], nr_of_origins=-1, max_tau=80)
            self.assertEqual(max(msd_capped.keys()), 80)
            self.assertEqual(len(msd_capped), 8)

    def test_timestep_reset_policy(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            data_path = tmp_dir / "init.data"
            dump_path = tmp_dir / "reset.lammpstrj"
            _write_data_file(data_path, 2, 20.0)

            timesteps = [0, 10, 20, 5, 15, 25]
            frames: list[str] = []
            for f, ts in enumerate(timesteps):
                frames.append(
                    f"ITEM: TIMESTEP\n{ts}\n"
                    "ITEM: NUMBER OF ATOMS\n2\n"
                    "ITEM: BOX BOUNDS pp pp pp\n0.0 20.0\n0.0 20.0\n0.0 20.0\n"
                    "ITEM: ATOMS id type x y z ix iy iz\n"
                    "1 1 0.0 0.0 0.0 0 0 0\n"
                    f"2 1 {1.0 + f} 0.0 0.0 0 0 0\n"
                )
            dump_path.write_text("".join(frames), encoding="utf-8")

            seq = UniverseSequence()
            seq.initialize_from_dump_file(str(data_path), str(dump_path))

            # Pair distances/vectors never drop frames
            self.assertEqual(seq.compute_distance_from_to_atoms([1], [2]).shape, (6, 1))
            self.assertEqual(
                seq.compute_vector_from_to_atoms([1], [2]).shape, (6, 1, 3)
            )

            with self.assertRaises(RuntimeError):
                seq.compute_msd_for_atoms([2])
            with self.assertRaises(RuntimeError):
                seq.compute_distance_autocorrelation_from_to([1], [2])

            msd = seq.compute_msd_for_atoms(
                [2],
                timestep_reset_policy=TimestepResetPolicy.USE_AFTER_LAST_RESET,
            )
            self.assertAlmostEqual(msd[10], 1.0)
            self.assertAlmostEqual(msd[20], 4.0)

            acf = seq.compute_distance_autocorrelation_from_to(
                [1],
                [2],
                timestep_reset_policy=TimestepResetPolicy.USE_AFTER_LAST_RESET,
            )
            self.assertAlmostEqual(acf[20], 24.0)

    def test_missing_columns_raise_runtime_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            data_path = tmp_dir / "init.data"
            no_id_path = tmp_dir / "no_id.lammpstrj"
            no_pos_path = tmp_dir / "no_pos.lammpstrj"
            _write_data_file(data_path, 2, 10.0)

            no_id_path.write_text(
                "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
                "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
                "ITEM: ATOMS type x y z\n"
                "1 0.0 0.0 0.0\n1 1.0 0.0 0.0\n",
                encoding="utf-8",
            )
            no_pos_path.write_text(
                "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
                "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
                "ITEM: ATOMS id type vx vy vz\n"
                "1 1 1.0 0.0 0.0\n2 1 0.0 1.0 0.0\n",
                encoding="utf-8",
            )

            seq_no_id = UniverseSequence()
            seq_no_id.initialize_from_dump_file(str(data_path), str(no_id_path))
            with self.assertRaises(RuntimeError):
                _ = seq_no_id[0]
            with self.assertRaises(RuntimeError):
                seq_no_id.compute_msd_for_atoms([1])

            seq_no_pos = UniverseSequence()
            seq_no_pos.initialize_from_dump_file(str(data_path), str(no_pos_path))
            with self.assertRaises(RuntimeError):
                _ = seq_no_pos[0]
            with self.assertRaises(RuntimeError):
                seq_no_pos.compute_msd_for_atoms([1])

    def test_velocities_angles_and_dihedrals_carry_over(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            data_path = tmp_dir / "init.data"
            dump_path = tmp_dir / "vel.lammpstrj"
            _write_data_file(data_path, 4, 20.0, with_angles_dihedrals=True)

            dump_path.write_text(
                "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n4\n"
                "ITEM: BOX BOUNDS pp pp pp\n0.0 20.0\n0.0 20.0\n0.0 20.0\n"
                "ITEM: ATOMS id type x y z ix iy iz vx vy vz\n"
                "1 1 0.0 0.0 0.0 0 0 0 1.0 0.0 0.0\n"
                "2 1 1.0 0.0 0.0 0 0 0 0.0 1.0 0.0\n"
                "3 1 2.0 0.0 0.0 0 0 0 0.0 0.0 1.0\n"
                "4 1 3.0 0.0 0.0 0 0 0 -1.0 0.0 0.0\n",
                encoding="utf-8",
            )

            seq = UniverseSequence()
            seq.initialize_from_dump_file(str(data_path), str(dump_path))
            u0 = seq[0]
            self.assertEqual(u0.get_nr_of_angles(), 2)
            self.assertEqual(u0.get_nr_of_dihedral_angles(), 1)
            self.assertAlmostEqual(u0.get_atom(1).get_property("vx"), 1.0)
            self.assertAlmostEqual(u0.get_atom(2).get_property("vy"), 1.0)
            self.assertAlmostEqual(u0.get_atom(3).get_property("vz"), 1.0)
            self.assertAlmostEqual(u0.compute_temperature(3), 2.0 / 3.0)


if __name__ == "__main__":
    unittest.main()
