import datetime
import os
import pathlib as pl
import pickle
import stat
import subprocess
import sys
import tempfile
import time
import unittest
from unittest import mock

import numpy as np
import pandas as pd
import pandas.testing as pd_testing

from pylimer_tools.utils.cache_utility import (
    do_cache,
    get_cache_file_name,
    get_file_fingerprint,
    load_cache,
)
from pylimer_tools.utils.data_utility import get_tail, unify_data_stepsizes
from tests.pylimer_tools.pdComparingTestCase import PandasComparingTestCase


class TestUtilFunctions(PandasComparingTestCase):
    def test_get_tail(self):
        test_dataframe = pd.DataFrame(
            [
                {"a": 1, "b": 2, "c": 3},
                {"a": 4, "b": 5, "c": 6},
                {"a": 1, "b": 2, "c": 3},
                {"a": 1, "b": 2, "c": 3},
            ]
        )
        half_df = test_dataframe.tail(2)
        self.assertEqual(get_tail(test_dataframe), half_df)
        self.assertEqual(get_tail(test_dataframe, max_percentage=1), test_dataframe)
        self.assertEqual(
            get_tail(test_dataframe, percentage=0.1, max_percentage=0.5), half_df
        )
        self.assertEqual(
            get_tail(test_dataframe, percentage=0.5, max_percentage=1, min_n=1), half_df
        )
        self.assertEqual(
            get_tail(test_dataframe, percentage=0.1, max_percentage=1, min_n=2), half_df
        )

        self.assertEqual(get_tail([0, 1, 2, 3]), [2, 3])
        self.assertEqual(get_tail([0, 1, 2, 3], percentage=0.0, min_n=0), [])
        self.assertEqual(
            get_tail(test_dataframe, percentage=0.0, min_n=0),
            test_dataframe.iloc[0:0],
        )

    def test_get_tail_limits(self) -> None:
        data = list(range(1000))
        # max_percentage limits a larger percentage and min_n
        self.assertEqual(len(get_tail(data, percentage=0.8, max_percentage=0.5)), 500)
        self.assertEqual(len(get_tail(data, percentage=0.1, min_n=700)), 500)
        self.assertEqual(len(get_tail(data, percentage=0.29, min_n=0)), 290)
        self.assertEqual(len(get_tail(data[:100], percentage=0.29, min_n=0)), 29)
        for kwargs in (
            {"percentage": -0.2},
            {"percentage": 1.1},
            {"percentage": float("nan")},
            {"max_percentage": -0.1},
            {"max_percentage": 1.5},
            {"min_n": -1},
        ):
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                get_tail(data, **kwargs)

    def test_unify_decimal_step_sizes(self) -> None:
        nr_of_rows = 200_000
        times = np.arange(nr_of_rows) * 0.1
        df = pd.DataFrame({"t": times})
        self.assertEqual(len(unify_data_stepsizes(df, "t", step_size=0.1)), nr_of_rows)
        self.assertEqual(len(unify_data_stepsizes(df, "t")), nr_of_rows)

        extra = pd.DataFrame({"t": np.append(times, [0.05, 0.11, np.nan])})
        self.assertEqual(
            unify_data_stepsizes(extra, "t", step_size=0.1)["t"].tolist(),
            times.tolist(),
        )
        # integers are compared exactly, however large the step size is
        steps = pd.DataFrame({"t": [0, 10**8, 10**8 + 1, 2 * 10**8]})
        self.assertEqual(
            len(
                unify_data_stepsizes(
                    steps, "t", step_size=10**8, max_expected_step_size=1e9
                )
            ),
            3,
        )
        for kwargs in ({"step_size": -0.1}, {"tolerance": -1e-6}, {"tolerance": 0.5}):
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                unify_data_stepsizes(df, "t", **kwargs)

    def test_unify_step_sizes_polars(self) -> None:
        try:
            import polars
        except ImportError:
            self.skipTest("polars is not installed")
        df = polars.DataFrame({"t": [0.0, 0.1, 0.2, 0.25, 0.30000000000000004]})
        self.assertEqual(len(unify_data_stepsizes(df, "t", step_size=0.1)), 4)
        self.assertEqual(len(unify_data_stepsizes(df, "t")), 4)
        steps = polars.DataFrame({"t": [0, 10, 15, 20]})
        self.assertEqual(unify_data_stepsizes(steps, "t")["t"].to_list(), [0, 10, 20])

    def test_unify_step_sizes(self):
        test_dataframe = pd.DataFrame(
            [{"a": 1, "b": 0}, {"a": 2, "b": 0}, {"a": 2.5, "b": 0}, {"a": 3, "b": 0}]
        )
        expected_result = pd.DataFrame(
            [{"a": 1.0, "b": 0}, {"a": 2.0, "b": 0}, {"a": 3.0, "b": 0}]
        ).reset_index(drop=True)

        res = unify_data_stepsizes(test_dataframe, key="a").reset_index(drop=True)
        self.assertEqual(expected_result, res)

        with self.assertWarns(Warning):
            unify_data_stepsizes(test_dataframe, key="a", max_expected_step_size=0.5)

        one_row_df = pd.DataFrame([{"a": 1, "b": 2}])
        self.assertEqual(unify_data_stepsizes(one_row_df, key="a"), one_row_df)

    def test_cache_utility(self):
        test_dataframe = pd.DataFrame(
            [{"a": 1, "b": 0}, {"a": 2, "b": 0}, {"a": 2.5, "b": 0}, {"a": 3, "b": 0}]
        )
        suffix = "test.out"
        with tempfile.TemporaryDirectory() as tmp_dir:
            file = os.path.join(tmp_dir, "any_file.txt")
            with open(file, "w") as test_file:
                test_file.write("TEST\n")

            past_time = time.time() - 10.0
            os.utime(file, (past_time, past_time))

            # now, test cache capabilities
            do_cache(test_dataframe, file, suffix, tmp_dir=tmp_dir)
            path = pl.Path(get_cache_file_name(file, suffix, tmp_dir=tmp_dir))
            self.assertTrue(path.is_file())
            cached_df = load_cache(file, suffix, tmp_dir=tmp_dir)
            self.assertEqual(test_dataframe, cached_df)

            # and the receival of a warning for non-files
            do_cache(test_dataframe, "non-ex-file", suffix, tmp_dir=tmp_dir)
            path = pl.Path(get_cache_file_name("non-ex-file", suffix, tmp_dir=tmp_dir))
            self.assertTrue(path.is_file())
            with self.assertWarns(Warning):
                loaded_data = load_cache("non-ex-file", suffix, tmp_dir=tmp_dir)
                self.assertEqual(test_dataframe, loaded_data)

            # test that the cache returns empty if not written yet...
            self.assertIsNone(load_cache(file, "non-ex-suffix", tmp_dir=tmp_dir))
            # ...or if the file has been modified
            future_time = time.time() + 10.0
            os.utime(file, (future_time, future_time))
            self.assertIsNone(load_cache(file, suffix, tmp_dir=tmp_dir))

            # test pathlib.Path support
            path_obj = pl.Path(file)
            past_time2 = time.time() - 10.0
            os.utime(path_obj, (past_time2, past_time2))
            do_cache(test_dataframe, path_obj, "path-test", tmp_dir=pl.Path(tmp_dir))
            loaded_from_path = load_cache(
                path_obj, "path-test", tmp_dir=pl.Path(tmp_dir)
            )
            self.assertEqual(test_dataframe, loaded_from_path)

    @staticmethod
    def _write_old_file(path: pl.Path, content: str) -> None:
        path.write_text(content)
        past_time = time.time() - 3600.0
        os.utime(path, (past_time, past_time))

    def test_cache_distinguishes_relative_paths_and_file_lists(self) -> None:
        previous_dir = os.getcwd()
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = pl.Path(tmp_dir)
            try:
                for name in ("sim_a", "sim_b"):
                    (root / name).mkdir()
                    self._write_old_file(root / name / "log.lammps", name)
                os.chdir(root / "sim_a")
                do_cache("from a", "log.lammps", "s", tmp_dir=tmp_dir)
                self.assertEqual(
                    load_cache("log.lammps", "s", tmp_dir=tmp_dir), "from a"
                )
                os.chdir(root / "sim_b")
                self.assertIsNone(load_cache("log.lammps", "s", tmp_dir=tmp_dir))
                # the same file by another path
                (root / "link").symlink_to(root / "sim_a")
                self.assertEqual(
                    load_cache(root / "link" / "log.lammps", "s", tmp_dir=tmp_dir),
                    "from a",
                )
            finally:
                os.chdir(previous_dir)
        names = {
            get_cache_file_name(files, suffix)
            for files, suffix in (
                (["/ab", "/c"], "s"),
                (["/a", "/b/c"], "s"),
                (["/ab"], "/c"),
                ("/ab/c", "s"),
                (None, "s"),
                (None, "/ab"),
            )
        }
        self.assertEqual(len(names), 6)

    def test_cache_detects_all_modifications(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            file = pl.Path(tmp_dir) / "data.txt"

            def store() -> None:
                self._write_old_file(file, "1")
                do_cache("cached", file, "s", tmp_dir=tmp_dir)
                self.assertEqual(load_cache(file, "s", tmp_dir=tmp_dir), "cached")

            # replaced by a file that is even older than the original one
            store()
            file.write_text("2")
            os.utime(file, (1000.0, 1000.0))
            self.assertIsNone(load_cache(file, "s", tmp_dir=tmp_dir))
            self.assertEqual(
                load_cache(file, "s", tmp_dir=tmp_dir, anyway=True), "cached"
            )

            # other content, but the same modification time
            store()
            info = file.stat()
            file.write_text("12")
            os.utime(file, ns=(info.st_atime_ns, info.st_mtime_ns))
            self.assertIsNone(load_cache(file, "s", tmp_dir=tmp_dir))

            # modified while it was read
            self._write_old_file(file, "1")
            fingerprint = get_file_fingerprint(file)
            self._write_old_file(file, "123")
            do_cache("cached", file, "s", tmp_dir=tmp_dir, fingerprint=fingerprint)
            self.assertIsNone(load_cache(file, "s", tmp_dir=tmp_dir))

            # modified so recently that another change could go unnoticed
            file.write_text("4")
            do_cache("cached", file, "s", tmp_dir=tmp_dir)
            self.assertIsNone(load_cache(file, "s", tmp_dir=tmp_dir))

    def test_corrupted_cache_is_ignored(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            file = pl.Path(tmp_dir) / "data.txt"
            self._write_old_file(file, "1")
            for key in (file, "non-existent-key"):
                do_cache({"a": 1}, key, "s", tmp_dir=tmp_dir)
                cache_file = pl.Path(get_cache_file_name(key, "s", tmp_dir=tmp_dir))
                content = cache_file.read_bytes()
                for corrupted in (
                    b"",
                    content[: len(content) // 2],
                    content[:-3],
                    b"garbage",
                    pickle.dumps("no fingerprint"),
                    pickle.dumps(3),
                ):
                    with self.subTest(key=key, corrupted=corrupted):
                        cache_file.write_bytes(corrupted)
                        with self.assertWarnsRegex(UserWarning, "Loading the cache"):
                            self.assertIsNone(load_cache(key, "s", tmp_dir=tmp_dir))
                do_cache({"a": 1}, key, "s", tmp_dir=tmp_dir)
                self.assertEqual(
                    load_cache(key, "s", tmp_dir=tmp_dir, disable_warnings=True),
                    {"a": 1},
                )

    def test_cache_is_written_atomically(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            file = pl.Path(tmp_dir) / "data.txt"
            self._write_old_file(file, "1")
            do_cache("previous", file, "s", tmp_dir=tmp_dir)
            files_before = sorted(os.listdir(tmp_dir))
            with self.assertRaises(Exception):
                do_cache(["x" * 100_000, lambda: None], file, "s", tmp_dir=tmp_dir)
            self.assertEqual(load_cache(file, "s", tmp_dir=tmp_dir), "previous")
            self.assertEqual(sorted(os.listdir(tmp_dir)), files_before)

    @unittest.skipUnless(hasattr(os, "getuid"), "requires POSIX permissions")
    def test_default_cache_directory_is_private(self) -> None:
        with (
            tempfile.TemporaryDirectory() as tmp_dir,
            mock.patch("tempfile.gettempdir", return_value=tmp_dir),
        ):
            file = pl.Path(tmp_dir) / "data.txt"
            self._write_old_file(file, "1")
            do_cache("cached", file, "s")
            cache_dir = pl.Path(get_cache_file_name(file, "s")).parent
            self.assertEqual(stat.S_IMODE(cache_dir.stat().st_mode), 0o700)
            self.assertEqual(load_cache(file, "s"), "cached")

            def assert_rejected() -> None:
                with self.assertWarnsRegex(UserWarning, "Loading the cache"):
                    self.assertIsNone(load_cache(file, "s"))
                with self.assertWarnsRegex(UserWarning, "Writing the cache"):
                    do_cache("cached", file, "s")

            # accessible by others
            cache_dir.chmod(0o777)
            assert_rejected()
            cache_dir.chmod(0o700)

            # owned by somebody else
            other_user = os.getuid() + 1
            with (
                mock.patch(
                    "pylimer_tools.utils.cache_utility._get_default_cache_dir",
                    return_value=str(cache_dir),
                ),
                mock.patch("os.getuid", return_value=other_user),
            ):
                assert_rejected()

            # a symbolic link to a directory with suitable permissions
            target = pl.Path(tmp_dir) / "elsewhere"
            cache_dir.rename(target)
            cache_dir.symlink_to(target)
            assert_rejected()

    def test_utils_package_exports_lazily(self) -> None:
        code = (
            "import sys, pylimer_tools.utils as u; "
            "assert not {'pandas', 'pint'} & set(sys.modules); "
            "assert all(getattr(u, name) is not None for name in u.__all__); "
            "assert set(u.__all__) <= set(dir(u)); "
            "assert set(u.__all__) == set(u._MODULE_PER_NAME)"
        )
        subprocess.run([sys.executable, "-c", code], check=True)
        import pylimer_tools.utils as utils

        self.assertIs(utils.get_tail, get_tail)
        with self.assertRaises(AttributeError):
            utils.does_not_exist

    def test_mc_universe_generator_streaming_stats(self):
        from pylimer_tools_cpp import (
            MCUniverseGenerator,
            MEHPNetwork,
            MEHPSimulator,
            StrandCategory,
            sample_strand_beads_on_demand,
        )

        gen = MCUniverseGenerator(20.0, 20.0, 20.0)
        gen.set_seed(12345)
        gen.config_nr_of_mc_steps(3)
        gen.config_primary_loop_probability(0.0)
        gen.add_crosslinkers(25, 4, 2)
        gen.add_strands(50, [8] * 50, 1)
        gen.link_strands_to_conversion(0.9)
        gen.add_solvent_chains(4, 6, 1)

        u = gen.get_universe()
        cu = gen.get_crosslinker_universe()
        box = gen.get_box()

        bond_stats = gen.compute_bond_length_stats()
        cu_bond_stats = cu.compute_bond_length_stats(box, 3)
        u_bonds = u.compute_bond_lengths()
        self.assertEqual(bond_stats.nr_of_bonds, len(u_bonds))
        self.assertEqual(cu_bond_stats.nr_of_bonds, len(u_bonds))
        self.assertAlmostEqual(
            bond_stats.mean_bond_length,
            sum(u_bonds) / len(u_bonds),
            places=10,
        )
        self.assertAlmostEqual(
            bond_stats.mean_squared_bond_length,
            sum(b * b for b in u_bonds) / len(u_bonds),
            places=10,
        )

        self.assertEqual(gen.count_atom_types(), u.count_atom_types())
        self.assertEqual(cu.count_atom_types(), u.count_atom_types())
        for deg, cnt in gen.count_atoms_by_degree().items():
            self.assertEqual(cnt, len(u.get_atoms_by_degree(deg)))

        eff_func = gen.determine_effective_functionality_per_type()
        u_eff_func = u.determine_effective_functionality_per_type()
        self.assertEqual(set(eff_func.keys()), set(u_eff_func.keys()))
        for k, v in u_eff_func.items():
            self.assertAlmostEqual(eff_func[k], v, places=10)

        ee_net = gen.compute_end_to_end_stats(StrandCategory.NETWORK_STRAND)
        self.assertAlmostEqual(
            ee_net.mean_squared_end_to_end_distance,
            u.compute_mean_squared_end_to_end_distance(2, True, True),
            places=10,
        )
        ee_all = gen.compute_end_to_end_stats(StrandCategory.ALL)
        self.assertAlmostEqual(
            ee_all.mean_squared_end_to_end_distance,
            u.compute_mean_squared_end_to_end_distance(2, False, True),
            places=10,
        )

        bond_counts = gen.compute_strand_bond_counts(StrandCategory.ALL)
        self.assertEqual(sum(bond_counts), len(u_bonds))

        coords0 = sample_strand_beads_on_demand(box, cu, 0, cu.strand_seeds[0], 3)
        self.assertEqual(len(coords0), 3 * cu.beads_in_strand[0])

        net_cu = MEHPNetwork.from_crosslinker_universe(box, cu)
        net_gen = gen.get_mehp_network()
        self.assertEqual(net_cu.nr_of_springs, net_gen.nr_of_springs)
        self.assertEqual(net_cu.nr_of_strands, net_gen.nr_of_strands)
        self.assertEqual(net_cu.nr_of_nodes, net_gen.nr_of_nodes)

        sim_cu = MEHPSimulator(box, cu)
        sim_gen = gen.get_mehp_simulator()
        self.assertEqual(sim_cu.get_nr_of_springs(), sim_gen.get_nr_of_springs())
        self.assertEqual(sim_cu.get_nr_of_strands(), sim_gen.get_nr_of_strands())
        self.assertEqual(sim_cu.get_nr_of_nodes(), sim_gen.get_nr_of_nodes())


if __name__ == "__main__":
    unittest.main()
