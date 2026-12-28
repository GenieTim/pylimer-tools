#!/usr/bin/env python
"""Tests for compressed (.gz / .zst) LAMMPS data and dump file I/O."""

import gzip
import os
import tempfile
import unittest

from pylimer_tools_cpp import (
    CompressionFormat,
    DataFileReader,
    DataFileWriter,
    DumpFileReader,
    Universe,
)


def _make_sample_universe() -> Universe:
    universe = Universe(10.0, 12.0, 14.0)
    universe.add_atoms(
        [1, 2, 3, 4],
        [1, 1, 2, 1],
        [1.0, 2.5, 4.0, 6.2],
        [0.5, 1.5, 2.5, 3.5],
        [2.0, 3.0, 4.0, 5.0],
        [0, 1, 0, -1],
        [0, 0, 1, 0],
        [1, -1, 0, 0],
    )
    universe.add_bonds([1, 2, 3], [2, 3, 4])
    universe.set_masses({1: 1.0, 2: 2.5})
    return universe


class TestCompressedIO(unittest.TestCase):
    def test_compression_format_enum_exposed(self) -> None:
        self.assertIsNotNone(CompressionFormat.AUTO)
        self.assertIsNotNone(CompressionFormat.NONE)
        self.assertIsNotNone(CompressionFormat.GZIP)
        self.assertIsNotNone(CompressionFormat.ZSTD)

    def test_gzip_data_write_and_read(self) -> None:
        universe = _make_sample_universe()
        with tempfile.TemporaryDirectory() as tmpdir:
            gz_path = os.path.join(tmpdir, "system.data.gz")
            explicit_path = os.path.join(tmpdir, "system_explicit.dat")

            writer = DataFileWriter(universe)
            writer.config_compression(CompressionFormat.AUTO)
            writer.config_compression_level(3)
            try:
                writer.write_to_file(gz_path)
            except RuntimeError as exc:
                if "without zlib support" in str(exc):
                    self.skipTest("Built without zlib support")
                raise

            writer.config_compression(CompressionFormat.GZIP)
            writer.write_to_file(explicit_path)

            for path in (gz_path, explicit_path):
                reader = DataFileReader()
                reader.read(path)
                self.assertEqual(reader.get_nr_of_atoms(), 4)
                self.assertEqual(reader.get_nr_of_bonds(), 3)
                ids = reader.get_atom_ids()
                xs = reader.get_atom_x()
                self.assertEqual(sorted(ids), [1, 2, 3, 4])
                x_by_id = dict(zip(ids, xs))
                self.assertAlmostEqual(x_by_id[2], 2.5)
                self.assertEqual(reader.get_masses(), {1: 1.0, 2: 2.5})

    def test_gzip_dump_reader(self) -> None:
        dump_text = (
            "ITEM: TIMESTEP\n0\n"
            "ITEM: NUMBER OF ATOMS\n2\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 12\n0 14\n"
            "ITEM: ATOMS id type x y z\n"
            "1 1 1.0 2.0 3.0\n"
            "2 2 4.0 5.0 6.0\n"
            "ITEM: TIMESTEP\n10\n"
            "ITEM: NUMBER OF ATOMS\n2\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 12\n0 14\n"
            "ITEM: ATOMS id type x y z\n"
            "1 1 1.5 2.5 3.5\n"
            "2 2 4.5 5.5 6.5\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            gz_path = os.path.join(tmpdir, "traj.lammpstrj.gz")
            with gzip.open(gz_path, "wb") as handle:
                handle.write(dump_text.encode("utf-8"))

            try:
                reader = DumpFileReader(gz_path)
            except RuntimeError as exc:
                if "without zlib support" in str(exc):
                    self.skipTest("Built without zlib support")
                raise

            self.assertTrue(reader.is_compressed_file())
            self.assertEqual(reader.get_length(), 2)
            self.assertEqual(reader.get_numeric_values_for_at(0, "TIMESTEP", 0), [0.0])
            self.assertEqual(reader.get_numeric_values_for_at(1, "TIMESTEP", 0), [10.0])
            self.assertEqual(
                reader.get_numeric_values_for_at(1, "ATOMS", "x"), [1.5, 4.5]
            )
            # the reader keeps the file open, and Windows cannot delete open files
            del reader

    def test_zstd_data_write_and_read_if_supported(self) -> None:
        universe = _make_sample_universe()
        with tempfile.TemporaryDirectory() as tmpdir:
            zst_path = os.path.join(tmpdir, "system.data.zst")
            writer = DataFileWriter(universe)
            writer.config_compression(CompressionFormat.ZSTD)
            writer.config_compression_level(1)
            try:
                writer.write_to_file(zst_path)
            except RuntimeError as exc:
                if "without libzstd support" in str(exc):
                    self.skipTest("Built without libzstd support")
                raise

            reader = DataFileReader()
            reader.read(zst_path)
            self.assertEqual(reader.get_nr_of_atoms(), 4)
            self.assertEqual(reader.get_nr_of_bonds(), 3)
            self.assertAlmostEqual(reader.get_atom_z()[3], 5.0)

    def test_negative_compression_level_rejected(self) -> None:
        writer = DataFileWriter(_make_sample_universe())
        with self.assertRaises(ValueError):
            writer.config_compression_level(-1)


if __name__ == "__main__":
    unittest.main()
