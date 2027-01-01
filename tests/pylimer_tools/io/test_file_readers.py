#!/usr/bin/env python
import io
import os
import pathlib as pl
import tempfile
import unittest
from unittest import mock

import pandas as pd

from pylimer_tools.io.extract_thermo_data import (
    _is_numeric_string,
    detect_headers,
    extract_thermo_params,
    get_thermo_cache_name_suffix,
    read_multi_section_separated_value_file,
    read_one_group,
)
from pylimer_tools.io.read_lammps_output_file import (
    read_averages_file,
    read_correlation_file,
    read_data_file,
    read_dump_file,
    read_histogram_file,
    read_log_file,
)
from pylimer_tools.io.read_pylimer_tools_output_file import read_avg_file
from pylimer_tools.utils.cache_utility import get_cache_file_name
from pylimer_tools.utils.optimize_dataframe import reduce_mem_usage
from pylimer_tools_cpp import (
    AtomStyle,
    AveFileReader,
    ComputedDoubleValues,
    DataFileReader,
    DPDSimulator,
    DumpFileReader,
    OutputConfiguration,
    Universe,
    UniverseSequence,
)
from tests.pylimer_tools.pd_comparing_test_case import PandasComparingTestCase


class TestFileReader(PandasComparingTestCase):
    def test_thermo_data_reader(self):
        thermo_file = os.path.join(
            os.path.dirname(__file__), "../fixtures/thermo_file.dat"
        )
        # this header does not include "Volume"
        header = "Step Temp E_pair E_mol TotEng Press"
        read_data = extract_thermo_params(thermo_file, header=header, use_cache=False)
        self.assertIsInstance(read_data, pd.DataFrame)
        self.assertTrue("Volume" in read_data.columns)
        # read again. this time from cache
        read_data2 = extract_thermo_params(thermo_file, header=header)
        self.assertIsInstance(read_data2, pd.DataFrame)
        self.assert_dataframe_equal(read_data, read_data2)
        # read again. this time with a header list (whatever)
        read_data3 = extract_thermo_params(
            thermo_file, header=[header], use_cache=False
        )
        self.assertIsInstance(read_data3, pd.DataFrame)
        self.assert_dataframe_equal(read_data3, read_data2)
        reduced_df = reduce_mem_usage(read_data)
        self.assertIsInstance(reduced_df, pd.DataFrame)
        self.assertFalse(reduced_df.empty)
        # cleanup: delete cache file
        os.remove(
            get_cache_file_name(thermo_file, get_thermo_cache_name_suffix(header))
        )
        # test: empty file
        empty_data = extract_thermo_params(
            os.path.join(os.path.dirname(__file__), "../fixtures/empty_file.txt")
        )
        self.assertTrue(empty_data.empty)

        # test: check if we can deduce the header
        detected_headers = detect_headers(thermo_file, max_nr_of_lines_to_read=150)
        self.assertListEqual(detected_headers, ["Step Temp E_pair E_mol TotEng Press"])
        # again, this time from cache
        detected_headers2 = detect_headers(thermo_file, max_nr_of_lines_to_read=150)
        self.assertListEqual(detected_headers2, detected_headers)
        # use them to read the file
        read_data5 = extract_thermo_params(thermo_file, header=detected_headers)
        detected_headers = detect_headers(thermo_file, max_nr_of_lines_to_read=1500000)
        self.assertListEqual(
            detected_headers,
            [
                "Step Temp E_pair E_mol TotEng Press",
                "Step Temp E_pair E_mol TotEng Press Volume",
                "Step Temp E_pair E_mol TotEng Press",
                "Step Temp PotEng 2",
                "Step Temp PotEng 2",
            ],
        )
        read_data4 = read_log_file(thermo_file, lines_to_read_to_detect_header=500)
        self.assertListEqual(list(read_data4.columns), list(read_data5.columns))
        self.assertListEqual(list(read_data.columns), list(read_data4.columns))
        self.assert_dataframe_equal(read_data4, read_data5, check_dtype=False)
        self.assert_dataframe_equal(
            read_data, reduce_mem_usage(read_data4), check_dtype=False
        )

    def test_thermo_header_is_validated(self) -> None:
        for header, error in (("", ValueError), ([], ValueError), (5, TypeError)):
            with self.subTest(header=header), self.assertRaises(error):
                read_one_group(io.StringIO("Step Temp\n1 2\n"), header=header)

    def test_thermo_cache_suffix_distinguishes_parameters(self) -> None:
        suffixes = {
            get_thermo_cache_name_suffix(["Step Temp", "Press"], 50, 5),
            get_thermo_cache_name_suffix(["Step", "Temp Press"], 50, 5),
            get_thermo_cache_name_suffix(["Step Temp", "Press"], 5, 5),
            get_thermo_cache_name_suffix(["Step Temp", "Press"], 5, 55),
            get_thermo_cache_name_suffix(["Step Temp", "Press"], 55, 5),
            get_thermo_cache_name_suffix(None, 55, 5),
        }
        self.assertEqual(len(suffixes), 6)

    @mock.patch("pylimer_tools.io.extract_thermo_data.pd.read_csv")
    def test_pd_csv_read_fail(self, mock_csv_reader):
        mock_csv_reader.side_effect = Exception
        thermo_file = os.path.join(
            os.path.dirname(__file__), "../fixtures/thermo_file.dat"
        )
        header = "Step Temp E_pair E_mol TotEng Press Volume"
        with self.assertWarns(Warning):
            read_data = extract_thermo_params(
                thermo_file, header=header, use_cache=False
            )
            self.assertIsInstance(read_data, pd.DataFrame)
            self.assertTrue(read_data.empty)
            self.assertTrue(mock_csv_reader.called)

    def test_lammps_data_reader(self):
        data_file = os.path.join(
            os.path.dirname(__file__), "../fixtures/lammps_data_file.out"
        )
        universe = read_data_file(data_file, [AtomStyle.BOND])
        self.assertIsInstance(universe, Universe)
        self.assertEqual(universe.get_nr_of_atoms(), 3000)

        # expectedKeys = ["N_atoms", "N_Atypes", "N_Btypes", "masses", "Lx", "Ly",
        #                 "Lz", "xlo", "xhi", "ylo", "yhi", "zlo", "zhi", "atom_data", "bond_data"]
        # for key in expectedKeys:
        #     self.assertTrue(key in data)
        #     self.assertIsNotNone(data[key])
        # # and with cache
        # data2 = readLammpData(data_file, use_cache=True)
        # for key in data:
        #     self.assertEqual(data2[key], data[key])

    def test_lammps_dump_reader(self):
        data_file = os.path.join(
            os.path.dirname(__file__), "../fixtures/lammps_data_file_small.out"
        )
        dump_file = os.path.join(
            os.path.dirname(__file__), "../fixtures/lammps_dump_small.lammpstrj"
        )
        universe_sequence = read_dump_file(data_file, dump_file)
        self.assertIsInstance(universe_sequence, UniverseSequence)
        universe = universe_sequence.at_index(0)
        self.assertIsInstance(universe, Universe)
        self.assertEqual(universe_sequence.get_length(), 1)
        self.assertEqual(len(universe_sequence), 1)
        universe = universe_sequence.at_index(0)
        self.assertEqual(universe.get_nr_of_atoms(), 12)
        universe_sequence2 = read_dump_file(data_file, dump_file, [AtomStyle.BOND])
        self.assertIsInstance(universe_sequence2, UniverseSequence)
        universe = universe_sequence2.at_index(0)
        self.assertEqual(universe.get_nr_of_atoms(), 12)

    def test_lammps_crlf_and_no_trailing_newline(self):
        with tempfile.TemporaryDirectory() as tmp_dir:
            tmp_path = pl.Path(tmp_dir)
            data_path = tmp_path / "crlf_data.out"
            dump_path = tmp_path / "crlf_dump.lammpstrj"

            data_bytes = (
                b"LAMMPS data file\r\n"
                b"2 atoms\r\n"
                b"1 bonds\r\n"
                b"1 atom types\r\n"
                b"1 bond types\r\n"
                b"0.0 10.0 xlo xhi\r\n"
                b"0.0 10.0 ylo yhi\r\n"
                b"0.0 10.0 zlo zhi\r\n"
                b"\r\n"
                b"Masses\r\n"
                b"\r\n"
                b"1 1.0\r\n"
                b"\r\n"
                b"Atoms # bond\r\n"
                b"\r\n"
                b"1 1 1 1.0 2.0 3.0 0 0 0\r\n"
                b"2 1 1 4.0 5.0 6.0 0 0 0\r\n"
                b"\r\n"
                b"Bonds\r\n"
                b"\r\n"
                b"1 1 1 2"
            )
            data_path.write_bytes(data_bytes)

            dump_bytes = (
                b"ITEM: TIMESTEP\r\n"
                b"15\r\n"
                b"ITEM: NUMBER OF ATOMS\r\n"
                b"2\r\n"
                b"ITEM: BOX BOUNDS pp pp pp\r\n"
                b"0.0 10.0\r\n"
                b"0.0 10.0\r\n"
                b"0.0 10.0\r\n"
                b"ITEM: ATOMS id type x y z\r\n"
                b"1 1 2.0 3.0 4.0\r\n"
                b"2 1 5.0 6.0 7.0"
            )
            dump_path.write_bytes(dump_bytes)

            universe = read_data_file(data_path, [AtomStyle.BOND])
            self.assertEqual(universe.get_nr_of_atoms(), 2)
            self.assertEqual(universe.get_nr_of_bonds(), 1)

            seq = read_dump_file(data_path, dump_path, [AtomStyle.BOND])
            self.assertEqual(len(seq), 1)
            step_universe = seq.at_index(0)
            self.assertEqual(step_universe.get_nr_of_atoms(), 2)
            self.assertEqual(step_universe.get_nr_of_bonds(), 1)
            self.assertAlmostEqual(step_universe.get_atom(1).get_x(), 2.0)

            # Auto-detected Atoms # full without Masses + shifted box xs/ys/zs dump
            shifted_data = tmp_path / "shifted_full.out"
            shifted_dump = tmp_path / "shifted_scaled.lammpstrj"
            shifted_data.write_bytes(
                b"LAMMPS shifted box data\r\n"
                b"1 atoms\r\n"
                b"1 atom types\r\n"
                b"-5.0 5.0 xlo xhi\r\n"
                b"2.0 12.0 ylo yhi\r\n"
                b"-10.0 0.0 zlo zhi\r\n"
                b"\r\n"
                b"Atoms # full\r\n"
                b"\r\n"
                b"1 1 1 -0.25 0.0 7.0 -5.0\r\n"
            )
            shifted_dump.write_bytes(
                b"ITEM: TIMESTEP\r\n"
                b"1\r\n"
                b"ITEM: NUMBER OF ATOMS\r\n"
                b"1\r\n"
                b"ITEM: ATOMS id type xs ys zs\r\n"
                b"1 1 0.5 0.25 0.8\r\n"
            )
            u_full = read_data_file(shifted_data)
            self.assertEqual(u_full.get_nr_of_atoms(), 1)
            self.assertAlmostEqual(u_full.get_atom(1).get_property("charge"), -0.25)

            shifted_seq = read_dump_file(shifted_data, shifted_dump)
            shifted_step = shifted_seq.at_index(0)
            self.assertAlmostEqual(shifted_step.get_atom(1).get_x(), 0.0)
            self.assertAlmostEqual(shifted_step.get_atom(1).get_y(), 4.5)
            self.assertAlmostEqual(shifted_step.get_atom(1).get_z(), -2.0)

    def test_hybrid_atom_styles(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            tmp_path = pl.Path(tmp_dir)

            # 3+ hybrid sub-styles without Atoms # comment, passed via list
            hybrid_no_hdr = tmp_path / "hybrid_multi.out"
            hybrid_no_hdr.write_text(
                "Hybrid multi-style data\n"
                "1 atoms\n"
                "1 atom types\n"
                "0.0 10.0 xlo xhi\n"
                "0.0 10.0 ylo yhi\n"
                "0.0 10.0 zlo zhi\n\n"
                "Atoms\n\n"
                "1 1 1.0 2.0 3.0 5 -0.5 1.5 0.9 0.1 0.2 0.3\n"
            )
            styles = [
                AtomStyle.HYBRID,
                AtomStyle.FULL,
                AtomStyle.SPHERE,
                AtomStyle.DIPOLE,
            ]
            reader = DataFileReader()
            reader.read(str(hybrid_no_hdr), styles)
            self.assertEqual(reader.get_molecule_ids().tolist(), [5])
            extra = reader.get_additional_atom_data()
            self.assertAlmostEqual(extra["charge"][0], -0.5)
            self.assertAlmostEqual(extra["diameter"][0], 1.5)
            self.assertAlmostEqual(extra["density"][0], 0.9)
            self.assertAlmostEqual(extra["mux"][0], 0.1)

            universe = read_data_file(hybrid_no_hdr, atom_style=styles)
            self.assertEqual(universe.get_nr_of_atoms(), 1)
            self.assertAlmostEqual(universe.get_atom(1).get_property("charge"), -0.5)
            self.assertAlmostEqual(universe.get_atom(1).get_property("diameter"), 1.5)
            self.assertAlmostEqual(universe.get_atom(1).get_property("muz"), 0.3)

            # Dump file initialization respects hybrid atom_style
            hybrid_dump = tmp_path / "hybrid_multi.lammpstrj"
            hybrid_dump.write_text(
                "ITEM: TIMESTEP\n"
                "10\n"
                "ITEM: NUMBER OF ATOMS\n"
                "1\n"
                "ITEM: BOX BOUNDS pp pp pp\n"
                "0.0 10.0\n"
                "0.0 10.0\n"
                "0.0 10.0\n"
                "ITEM: ATOMS id type x y z\n"
                "1 1 4.0 5.0 6.0\n"
            )
            dump_seq = read_dump_file(hybrid_no_hdr, hybrid_dump, atom_style=styles)
            self.assertEqual(len(dump_seq), 1)
            self.assertAlmostEqual(dump_seq.at_index(0).get_atom(1).get_x(), 4.0)

            # Auto-detected hybrid with tdpd 3 species
            tdpd_file = tmp_path / "hybrid_tdpd.out"
            tdpd_file.write_text(
                "Hybrid bond tdpd 3\n"
                "1 atoms\n"
                "1 atom types\n"
                "0.0 10.0 xlo xhi\n"
                "0.0 10.0 ylo yhi\n"
                "0.0 10.0 zlo zhi\n\n"
                "Atoms # hybrid bond tdpd 3\n\n"
                "1 1 1.0 2.0 3.0 9 0.25 0.5 0.75\n"
            )
            u_tdpd = read_data_file(tdpd_file)
            self.assertAlmostEqual(u_tdpd.get_atom(1).get_property("cc1"), 0.25)
            self.assertAlmostEqual(u_tdpd.get_atom(1).get_property("cc2"), 0.5)
            self.assertAlmostEqual(u_tdpd.get_atom(1).get_property("cc3"), 0.75)

    def test_averages_reader(self):
        data_file = os.path.join(
            os.path.dirname(__file__), "../fixtures/example_avg_file.out.avg.txt"
        )
        data = read_averages_file(data_file)
        self.assertEqual(len(data), 5)
        self.assertEqual(data["TimeStep"].iloc[0], 100)
        self.assertEqual(data["TimeStep"].iloc[4], 500)
        self.assertEqual(data["else"].iloc[4], 9000)

    def test_vector_averages_reader(self):
        data_file = os.path.join(
            os.path.dirname(__file__),
            "../fixtures/example_vec_avg_file.out.vec-avg.txt",
        )
        data = read_averages_file(data_file)
        self.assertIsInstance(data, pd.DataFrame)
        self.assertEqual(len(data), 9)
        self.assertEqual(data["TimeStep"].iloc[0], 100)
        self.assertEqual(data["TimeStep"].iloc[4], 200)
        self.assertEqual(len(data["TimeStep"].unique()), 3)
        self.assertEqual(data["value2"].iloc[4], 4000)
        self.assertEqual(data["value1"].iloc[4], 2.3)
        data2 = read_histogram_file(data_file)
        self.assert_dataframe_equal(data, data2)

    def test_correlation_reader(self):
        data_file = os.path.join(
            os.path.dirname(__file__),
            "../fixtures/example_correlation_file.out.corr.txt",
        )
        data = read_correlation_file(data_file)
        self.assertIsInstance(data, pd.DataFrame)
        self.assertEqual(len(data["Timestep"].unique()), 2)
        self.assertEqual(len(data), 118)
        # again, from cache
        data2 = read_correlation_file(data_file)
        self.assert_dataframe_equal(data, data2)

    def test_multisection_file(self):
        data_file = os.path.join(
            os.path.dirname(__file__), "../fixtures/example_multisection_value.txt"
        )
        data = read_multi_section_separated_value_file(data_file)
        self.assertIsInstance(data, pd.DataFrame)
        self.assertEqual(len(data["Header3"].unique()), 3)
        self.assertEqual(len(data["Step"].unique()), 4)
        self.assertEqual(len(data), 4)
        # again, from cache
        data2 = read_multi_section_separated_value_file(data_file)
        self.assert_dataframe_equal(data, data2)

    def test_multisection_separator_detection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            tmp_path = pl.Path(tmp_dir)

            # TSV with Stress[0,0] header and leading # comment lines
            tsv_path = tmp_path / "stress.tsv"
            tsv_path.write_text(
                "# header comment, with commas\n"
                "\n"
                "Step\tTemp\tStress[0,0]\n"
                "0\t1.0\t0.25\n"
                "1\t1.1\t0.50\n"
            )
            tsv_df = read_multi_section_separated_value_file(tsv_path, use_cache=False)
            self.assertListEqual(list(tsv_df.columns), ["Step", "Temp", "Stress[0,0]"])
            self.assertEqual(len(tsv_df), 2)
            self.assertAlmostEqual(tsv_df["Stress[0,0]"].iloc[1], 0.50)

            # CSV with leading # comment
            csv_path = tmp_path / "data.csv"
            csv_path.write_text(
                "# comment line\nStep,Temp,Press\n10,300.0,1.5\n20,305.0,2.5\n"
            )
            csv_df = read_multi_section_separated_value_file(csv_path, use_cache=False)
            self.assertListEqual(list(csv_df.columns), ["Step", "Temp", "Press"])
            self.assertEqual(len(csv_df), 2)
            self.assertEqual(csv_df["Step"].iloc[0], 10)

            # Semicolon-delimited with leading # comment
            semi_path = tmp_path / "data_semi.txt"
            semi_path.write_text(
                "# semicolon delimited\n"
                "Step;Temp;Energy\n"
                "1;298.0;-12.5\n"
                "2;299.0;-11.0\n"
            )
            semi_df = read_multi_section_separated_value_file(
                semi_path, use_cache=False
            )
            self.assertListEqual(list(semi_df.columns), ["Step", "Temp", "Energy"])
            self.assertEqual(len(semi_df), 2)
            self.assertAlmostEqual(semi_df["Energy"].iloc[0], -12.5)

    def test_multisection_types_cannot_be_told_from_the_first_row(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            path = pl.Path(tmp_dir) / "sections.txt"
            # "Count" is missing in the second section, "Temp" continues with decimals,
            # and "Press" has exponents with an explicit sign
            path.write_text(
                "Step Count Temp Press\n"
                "0 7 1 1e+05\n"
                "1 8 1.5 2.5E-01\n"
                "Step Temp Press\n"
                "2 2 3\n"
            )
            df = read_multi_section_separated_value_file(path, use_cache=False)
            self.assertTrue(pd.api.types.is_integer_dtype(df["Step"]))
            self.assertListEqual(df["Step"].tolist(), [0, 1, 2])
            self.assertListEqual(df["Count"].tolist()[:2], [7, 8])
            self.assertTrue(pd.isna(df["Count"].iloc[2]))
            self.assertListEqual(df["Temp"].tolist(), [1.0, 1.5, 2.0])
            self.assertListEqual(df["Press"].tolist(), [1e5, 0.25, 3.0])

            # broken values are still reported, also if the first one has a "+"
            for first_value in ("1", "1.5", "1e+05"):
                path.write_text(f"Step Temp\n0 {first_value}\n1 broken\n")
                with self.subTest(first_value=first_value):
                    with self.assertRaises(ValueError):
                        read_multi_section_separated_value_file(path, use_cache=False)

    def test_averages_file_with_aligned_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            path = pl.Path(tmp_dir) / "avg.txt"
            path.write_text(
                "# Averages\n# TimeStep a b\n100  3.2 5000 \n200 4.5\t6000 \n"
            )
            df = read_averages_file(path, use_cache=False)
            self.assertListEqual(list(df.columns), ["TimeStep", "a", "b"])
            self.assertListEqual(df["TimeStep"].tolist(), [100, 200])
            self.assertListEqual(df["a"].tolist(), [3.2, 4.5])
            self.assertListEqual(df["b"].tolist(), [5000, 6000])

    def test_read_avg_file(self):
        with tempfile.TemporaryDirectory() as tmp_dir:
            avg_path = pl.Path(tmp_dir) / "sim_avg.txt"
            avg_path.write_text(
                "# OutputStep Temp Press\n"
                "0 1.0 0.5\n"
                "1 1.1 0.6\n"
                "1 1.2 0.7\n"
                "2 -nan 0.8\n"
                "OutputStep Temp Press\n"
                "2 1.3 0.9\n"
            )
            df = read_avg_file(avg_path)
            self.assertEqual(len(df), 3)
            self.assertListEqual(df["OutputStep"].tolist(), [0, 1, 2])
            self.assertAlmostEqual(df.loc[df["OutputStep"] == 1, "Temp"].iloc[0], 1.2)
            # second call from cache
            df_cached = read_avg_file(avg_path)
            self.assert_dataframe_equal(df, df_cached)

    def test_read_avg_file_of_simulator(self):
        """The averages written by the simulators can be read by us and by pandas."""
        universe = Universe(5.0, 5.0, 5.0)
        universe.add_atoms(
            [1, 2], [1, 1], [1.0, 1.8], [1.0, 1.0], [1.0, 1.0], [0, 0], [0, 0], [0, 0]
        )
        universe.add_bonds([1], [2])
        value_sets = [
            [ComputedDoubleValues.TEMPERATURE],
            [ComputedDoubleValues.TEMPERATURE, ComputedDoubleValues.PRESSURE],
        ]
        for double_values in value_sets:
            with self.subTest(nr_of_values=len(double_values)):
                with tempfile.TemporaryDirectory() as tmp_dir:
                    avg_path = pl.Path(tmp_dir) / "avg.txt"
                    config = OutputConfiguration()
                    config.double_values = double_values
                    config.output_every = 2
                    config.filename = str(avg_path)
                    simulator = DPDSimulator(universe, seed="avg_output")
                    simulator.config_average_output([config])
                    simulator.run_simulation(6)

                    df = read_avg_file(avg_path)
                    self.assertListEqual(df["OutputStep"].tolist(), [2, 4, 6])
                    pandas_df = pd.read_csv(avg_path, sep="\t", comment="#")
                    self.assert_dataframe_equal(df, pandas_df)
                    # the readers for LAMMPS files support this header, too
                    self.assert_dataframe_equal(
                        df, read_averages_file(avg_path, use_cache=False, sep="\t")
                    )
                    reader = AveFileReader(str(avg_path))
                    self.assertListEqual(reader.get_column_names(), list(df.columns))
                    self.assertEqual(reader.get_nr_of_rows(), len(df))

    def test_pathlib_support_and_numeric_check(self):
        fixtures_dir = pl.Path(__file__).parent / "../fixtures"
        universe = read_data_file(
            fixtures_dir / "lammps_data_file_small.out", [AtomStyle.BOND]
        )
        self.assertEqual(universe.get_nr_of_atoms(), 12)

        avg_df = read_averages_file(
            fixtures_dir / "example_avg_file.out.avg.txt", use_cache=False
        )
        avg_df_cached = read_averages_file(
            fixtures_dir / "example_avg_file.out.avg.txt", use_cache=True
        )
        self.assert_dataframe_equal(avg_df, avg_df_cached)

        corr_df = read_correlation_file(
            fixtures_dir / "example_correlation_file.out.corr.txt"
        )
        self.assertEqual(len(corr_df), 118)

        msv_df = read_multi_section_separated_value_file(
            fixtures_dir / "example_multisection_value.txt"
        )
        self.assertEqual(len(msv_df), 4)

        self.assertFalse(_is_numeric_string(""))
        self.assertFalse(_is_numeric_string("   "))
        self.assertFalse(_is_numeric_string("..."))
        self.assertFalse(_is_numeric_string("-"))
        self.assertFalse(_is_numeric_string("e"))
        self.assertTrue(_is_numeric_string("-1.25e-3"))

    def test_dump_file_reader_columns_and_universe_sequence_missing_type(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            tmp_path = pl.Path(tmp_dir)
            data_path = tmp_path / "initial.out"
            dump_path = tmp_path / "varying.lammpstrj"

            data_path.write_text(
                "LAMMPS data file\n"
                "3 atoms\n"
                "2 bonds\n"
                "1 angles\n"
                "1 dihedrals\n"
                "2 atom types\n"
                "1 bond types\n"
                "1 angle types\n"
                "1 dihedral types\n"
                "0.0 10.0 xlo xhi\n"
                "0.0 10.0 ylo yhi\n"
                "0.0 10.0 zlo zhi\n\n"
                "Masses\n\n"
                "1 1.0\n"
                "2 2.0\n\n"
                "Atoms # bond\n\n"
                "1 1 1 1.0 2.0 3.0 0 0 0\n"
                "2 1 2 4.0 5.0 6.0 0 0 0\n"
                "3 1 1 7.0 8.0 9.0 0 0 0\n\n"
                "Bonds\n\n"
                "10 1 1 2\n"
                "11 1 2 3\n\n"
                "Angles\n\n"
                "20 1 1 2 3\n\n"
                "Dihedrals\n\n"
                "30 1 1 2 3 1\n"
            )

            df_reader = DataFileReader()
            df_reader.read(str(data_path))
            self.assertEqual(df_reader.get_bond_ids().tolist(), [10, 11])
            self.assertEqual(df_reader.get_nr_of_angles(), 1)
            self.assertEqual(df_reader.get_nr_of_angle_types(), 1)
            self.assertEqual(df_reader.get_angle_ids().tolist(), [20])
            self.assertEqual(df_reader.get_angle_types().tolist(), [1])
            self.assertEqual(df_reader.get_angle_from().tolist(), [1])
            self.assertEqual(df_reader.get_angle_via().tolist(), [2])
            self.assertEqual(df_reader.get_angle_to().tolist(), [3])
            self.assertEqual(df_reader.get_nr_of_dihedral_angles(), 1)
            self.assertEqual(df_reader.get_nr_of_dihedral_angle_types(), 1)
            self.assertEqual(df_reader.get_dihedral_angle_ids().tolist(), [30])
            self.assertEqual(df_reader.get_dihedral_angle_types().tolist(), [1])
            self.assertEqual(df_reader.get_dihedral_angle_from().tolist(), [1])
            self.assertEqual(df_reader.get_dihedral_angle_via1().tolist(), [2])
            self.assertEqual(df_reader.get_dihedral_angle_via2().tolist(), [3])
            self.assertEqual(df_reader.get_dihedral_angle_to().tolist(), [1])

            dump_path.write_text(
                "ITEM: TIMESTEP\n"
                "0\n"
                "ITEM: NUMBER OF ATOMS\n"
                "2\n"
                "ITEM: BOX BOUNDS pp pp pp\n"
                "0.0 10.0\n"
                "0.0 10.0\n"
                "0.0 10.0\n"
                "ITEM: ATOMS id x y z KE PE\n"
                "1 1.5 2.5 3.5 0.25 -1.0\n"
                "2 4.5 5.5 6.5 0.75 -2.0\n"
                "ITEM: TIMESTEP\n"
                "10\n"
                "ITEM: NUMBER OF ATOMS\n"
                "2\n"
                "ITEM: BOX BOUNDS pp pp pp\n"
                "0.0 10.0\n"
                "0.0 10.0\n"
                "0.0 10.0\n"
                "ITEM: ATOMS id type z y x FX\n"
                "1 2 3.75 2.75 1.75 0.1\n"
                "2 1 6.75 5.75 4.75 0.2\n"
            )

            reader = DumpFileReader(str(dump_path))
            reader.read()
            self.assertEqual(reader.get_length(), 2)
            self.assertTrue(reader.has_key(header_key="ATOMS"))
            self.assertTrue(reader.key_has_column(header_key="ATOMS", column_name="KE"))
            self.assertTrue(reader.key_has_column(header_key="ATOMS", column_name="FX"))
            self.assertEqual(
                reader.get_numeric_values_for_at(
                    frame_index=0, header_key="TIMESTEP", column_index=0
                ),
                [0.0],
            )
            self.assertEqual(
                reader.get_numeric_values_for_at(
                    frame_index=0, header_key="BOX BOUNDS", column_index=1
                ),
                [10.0, 10.0, 10.0],
            )
            self.assertEqual(
                reader.get_numeric_values_for_at(
                    frame_index=0, header_key="ATOMS", column_name="KE"
                ),
                [0.25, 0.75],
            )
            self.assertEqual(
                reader.get_string_values_for_at(
                    frame_index=1, header_key="ATOMS", column_name="FX"
                ),
                ["0.1", "0.2"],
            )
            reader.forget_at(0)
            self.assertTrue(reader.has_key(header_key="ATOMS"))
            with self.assertRaises(ValueError):
                reader.get_numeric_values_for_at(0, "ATOMS", "missing_col")
            with self.assertRaises(ValueError):
                reader.get_string_values_for_at(0, "TIMESTEP", "missing_col")
            with self.assertRaises(ValueError):
                reader.get_numeric_values_for_at(0, "ATOMS", "FX")

            seq = UniverseSequence()
            seq.initialize_from_dump_file(str(data_path), str(dump_path))
            self.assertEqual(len(seq), 2)

            u0 = seq.at_index(0)
            self.assertEqual(u0.get_atom(1).get_type(), 1)
            self.assertEqual(u0.get_atom(2).get_type(), 2)
            self.assertAlmostEqual(u0.get_atom(1).get_x(), 1.5)

            u1 = seq.at_index(1)
            self.assertEqual(u1.get_atom(1).get_type(), 2)
            self.assertEqual(u1.get_atom(2).get_type(), 1)
            self.assertAlmostEqual(u1.get_atom(1).get_x(), 1.75)
            self.assertAlmostEqual(u1.get_atom(1).get_z(), 3.75)


if __name__ == "__main__":
    unittest.main()
