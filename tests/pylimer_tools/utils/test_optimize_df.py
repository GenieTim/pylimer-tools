import numpy as np
import pandas as pd
from pylimer_tools.utils.optimize_dataframe import reduce_mem_usage
from tests.pylimer_tools.pd_comparing_test_case import PandasComparingTestCase


class TestOptimizeDf(PandasComparingTestCase):
    def test_separate_optimizations(self):
        class Object(object):
            pass

        test_object = Object()
        df = pd.DataFrame(
            [
                {
                    "testFloat": np.float64(1.01),
                    "testInt": np.int64(1e1),
                    "testObject": test_object,
                    "testUint64": np.uint64(np.iinfo(np.uint64).max - 1),
                    "testString": "strong",
                }
            ]
        )
        optimized_df = reduce_mem_usage(df, allow_float32=True, obj_to_category=True)

        expected_optimized_df = pd.DataFrame(
            [
                {
                    "testFloat": np.float32(1.01),
                    "testInt": np.int8(1e1),
                    "testObject": test_object,
                    "testUint64": np.uint64(np.iinfo(np.uint64).max - 1),
                    "testString": "strong",
                }
            ]
        )

        # the original is not modified
        self.assertEqual(df["testFloat"].dtype, np.float64)
        self.assertEqual(df["testInt"].dtype, np.int64)
        self.assertEqual(expected_optimized_df, optimized_df)

    def test_reduce_mem_usage(self):
        class Object(object):
            pass

        test_object = Object()
        df_extra = pd.DataFrame(
            [
                {
                    "testFloat": np.float64(1.01),
                    "testInt": np.int64(1e1),
                    "testObject": test_object,
                    "testUint64": np.uint64(np.iinfo(np.uint64).max - 1),
                    "testFloat64": np.float64(1e39),
                    "testString": "strong",
                }
            ]
        )

        reduced_mem_df = reduce_mem_usage(df_extra, inplace=True, allow_float32=True)
        self.assertIs(reduced_mem_df, df_extra)
        expected_reduced_mem_df = pd.DataFrame(
            [
                {
                    "testFloat": np.float32(1.01),
                    "testInt": np.int8(1e1),
                    "testObject": test_object,
                    "testUint64": np.uint64(np.iinfo(np.uint64).max - 1),
                    "testFloat64": np.float64(1e39),
                    "testString": "strong",
                }
            ]
        )
        self.assertEqual(expected_reduced_mem_df, df_extra)
        self.assertEqual(expected_reduced_mem_df, reduced_mem_df)

    def test_categories_are_initiated(self):
        class Object(object):
            def __init__(self, value):
                self.value = value

            def __eq__(self, other):
                if not isinstance(other, Object):
                    # don't attempt to compare against unrelated types
                    raise NotImplementedError
                return self.value == other.value

            def __hash__(self):
                return hash(self.value)

        test_object_1 = Object(0)
        test_object_2 = Object(2)

        df = pd.DataFrame(
            {
                "categoryThingy": [
                    test_object_1,
                    test_object_1,
                    test_object_1,
                    test_object_1,
                    test_object_2,
                    test_object_2,
                    test_object_1,
                    test_object_1,
                ],
                "value": [1.1, 1.2, 3.2, 1.3, 7.9, 8.9, 9.9, 10.0],
            }
        )
        reduced_df = reduce_mem_usage(df, obj_to_category=True)
        self.assertEqual(reduced_df["categoryThingy"].dtype, "category")

    def test_only_columns_of_one_type_become_categories(self) -> None:
        nr_of_rows = 20
        columns: dict[str, tuple[list[object], bool]] = {
            "strings": (["a", "b"], True),
            "strings_and_none": (["a", None], True),
            "ints": ([1, 2], True),
            "tuples": ([(1,), (2,)], True),
            "int_and_bool": ([1, True], False),
            "int_and_float": ([1, 1.0], False),
            "int_and_string": ([1, "1"], False),
            "int_and_numpy_int": ([1, np.int64(1)], False),
        }
        df = pd.DataFrame(
            {
                name: pd.Series(values * (nr_of_rows // 2), dtype=object)
                for name, (values, _) in columns.items()
            }
        )
        reduced = reduce_mem_usage(df, obj_to_category=True)
        for name, (values, is_category) in columns.items():
            with self.subTest(column=name):
                self.assertEqual(reduced[name].dtype == "category", is_category)
                self.assertListEqual(
                    reduced[name].dropna().tolist(), df[name].dropna().tolist()
                )

    def test_datetime_features(self):
        df = pd.DataFrame({"dateThingy": ["2022-08-12", "2021-07-13"]})
        optimized_df = reduce_mem_usage(df, datetime_features=["dateThingy"])
        self.assertTrue(
            len(
                optimized_df.loc[
                    :, [np.issubdtype(t, np.datetime64) for t in optimized_df.dtypes]
                ]
            )
            > 0
        )

    def test_datetime_format_is_the_same_for_the_whole_column(self):
        df = pd.DataFrame({"date": ["01/13/2024", "01/02/2024"]})
        reduced = reduce_mem_usage(df, datetime_features=["date"])
        self.assertListEqual(
            reduced["date"].tolist(),
            [pd.Timestamp(2024, 1, 13), pd.Timestamp(2024, 1, 2)],
        )
        # the format of the first entry does not match the second one
        df = pd.DataFrame({"date": ["02/01/2024", "13/01/2024"]})
        with self.assertRaises(ValueError):
            reduce_mem_usage(df, datetime_features=["date"])

    def test_deep_int_optimization(self):
        data = {}
        for i in range(52):
            data[str(i)] = np.uint64(2**i + 1)
        df = pd.DataFrame([data])
        optimized_df = reduce_mem_usage(df)
        for i in range(52):
            self.assertEqual(optimized_df[str(i)][0], 2**i + 1)

    def test_boundary_zero_bool_timedelta_and_string_dtypes(self):
        df = pd.DataFrame(
            {
                "zero_int": np.array([0, 127, -128], dtype=np.int64),
                "uint8_bound": np.array([0, 255, 1], dtype=np.uint64),
                "flag": [True, False, True],
                "td": pd.to_timedelta(["1D", "2D", "3D"]),
                "str_col": pd.Series(["a", "a", "a"], dtype="string"),
                "float_col": np.array([1.234567, 2.345678, 3.456789], dtype=np.float64),
            }
        )
        reduced = reduce_mem_usage(df, obj_to_category=True, allow_float32=True)
        self.assertEqual(reduced["zero_int"].dtype, np.int8)
        self.assertEqual(reduced["uint8_bound"].dtype, np.uint8)
        self.assertTrue(pd.api.types.is_bool_dtype(reduced["flag"].dtype))
        self.assertTrue(pd.api.types.is_timedelta64_dtype(reduced["td"].dtype))
        self.assertEqual(reduced["str_col"].dtype, "category")
        self.assertEqual(reduced["float_col"].dtype, np.float32)

    def test_empty_nullable_float16_and_complex_dtypes(self) -> None:
        truly_empty_df = pd.DataFrame()
        reduced_truly_empty = reduce_mem_usage(truly_empty_df, print_stats=True)
        self.assertTrue(reduced_truly_empty.empty)

        empty_df = pd.DataFrame({"a": pd.Series([], dtype=np.int64)})
        reduced_empty = reduce_mem_usage(empty_df, print_stats=True)
        self.assertTrue(reduced_empty.empty)
        self.assertEqual(reduced_empty["a"].dtype, np.int64)

        df = pd.DataFrame(
            {
                "nullable_int": pd.Series([1, pd.NA, 3], dtype="Int64"),
                "f16": np.array([1.5, 2.5, 3.5], dtype=np.float16),
                "cplx": np.array([1 + 2j, 3 + 4j, 5 + 6j], dtype=np.complex128),
            }
        )
        reduced = reduce_mem_usage(df)
        self.assertEqual(reduced["nullable_int"].dtype, pd.Int64Dtype())
        self.assertTrue(pd.isna(reduced["nullable_int"].iloc[1]))
        self.assertEqual(reduced["f16"].dtype, np.float16)
        self.assertEqual(reduced["cplx"].dtype, np.complex128)

    def test_values_are_preserved_by_default(self) -> None:
        df = pd.DataFrame(
            {
                "Step": np.array([2**24, 2**24 + 1, 2**24 + 2], dtype=np.float64),
                "kB": np.array([1.380649e-23, 1e-42, 0.1]),
                "id": np.array([3, 1, 200], dtype=np.int64),
            }
        )
        original = df.copy()
        reduced = reduce_mem_usage(df)
        self.assertEqual(df, original)
        self.assertEqual(reduced["Step"].dtype, np.float64)
        self.assertEqual(reduced["kB"].dtype, np.float64)
        # signed integers remain signed, such that differences can be negative
        self.assertEqual(reduced["id"].dtype, np.int16)
        self.assertEqual(reduced["id"].iloc[1] - reduced["id"].iloc[0], -2)
        for column in df.columns:
            self.assertTrue((reduced[column] == df[column]).all())

    def test_opt_in_conversions(self) -> None:
        df = pd.DataFrame(
            {
                "Step": np.array([2**24, 2**24 + 1, 2**24 + 2], dtype=np.float64),
                "small_steps": np.array([0.0, 100.0, 200.0]),
                "underflow": np.array([1.380649e-23, 1e-42, 0.1]),
                "overflow": np.array([1e39, 1.0, np.nan]),
                "special": np.array([np.nan, np.inf, 0.1]),
                "id": np.array([3, 1, 200], dtype=np.int64),
                "signed": np.array([-3, 1, 100], dtype=np.int64),
            }
        )
        reduced = reduce_mem_usage(df, allow_float32=True, allow_unsigned=True)
        for column in ("Step", "underflow", "overflow"):
            self.assertEqual(reduced[column].dtype, np.float64, column)
        for column in ("small_steps", "special"):
            self.assertEqual(reduced[column].dtype, np.float32, column)
        self.assertEqual(reduced["id"].dtype, np.uint8)
        self.assertEqual(reduced["signed"].dtype, np.int8)

    def test_categories_do_not_merge_values(self) -> None:
        df = pd.DataFrame(
            {
                "mixed": pd.Series([1, True, 1.0, 1], dtype=object),
                "lists": pd.Series([[1], [1], [1], [1]], dtype=object),
                "distinct": ["a", "b", "c", "d"],
                "repeated": ["a", "a", "a", "a"],
            }
        )
        reduced = reduce_mem_usage(df, obj_to_category=True)
        self.assertIs(reduced["mixed"].iloc[1], True)
        for column in ("mixed", "lists", "distinct"):
            self.assertEqual(reduced[column].dtype, df[column].dtype)
        self.assertEqual(reduced["repeated"].dtype, "category")

    def test_duplicate_column_names_are_rejected(self) -> None:
        with self.assertRaises(ValueError):
            reduce_mem_usage(pd.DataFrame([[1, 2]], columns=["a", "a"]))

    def test_metadata_is_kept(self) -> None:
        for columns in (
            pd.Index(["a", "b"], name="quantity"),
            pd.MultiIndex.from_tuples([("a", 1), ("b", 2)], names=["x", "y"]),
        ):
            df = pd.DataFrame([[1, 1.5], [2, 2.5]], columns=columns)
            df.attrs["source"] = "log.lammps"
            for inplace in (False, True):
                with self.subTest(columns=columns, inplace=inplace):
                    reduced = reduce_mem_usage(df.copy(), inplace=inplace)
                    self.assertEqual(reduced.attrs, df.attrs)
                    self.assertEqual(reduced.columns.names, df.columns.names)
                    self.assertTrue(reduced.columns.equals(df.columns))
