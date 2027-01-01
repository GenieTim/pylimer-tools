# pylimer_tools.utils package

## Submodules

## pylimer_tools.utils.cache_utility module

Cache the results of slow computations on files, e.g., of parsing large simulation outputs.

The cache is stored with [`pickle`](https://docs.python.org/3/library/pickle.html#module-pickle). As loading a pickle can execute arbitrary code,
the default cache directory is only accessible by the current user. If you pass
another directory, make sure that only trusted users can write to it.

### *class* pylimer_tools.utils.cache_utility.CacheEntry(file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]], suffix: [str](https://docs.python.org/3/builtins/stdtypes.html#str))

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

The cached result of reading some file(s).

Create it before reading the file: its state is determined at this point, such that
a file that changes while being read is not mistaken for current later on.

* **Parameters:**
  * **file** – The file(s) that will be read
  * **suffix** – Distinguishes different objects cached for the same file

#### load() → [Any](https://docs.python.org/3/library/typing.html#typing.Any)

Load the cached object, or None, see [`load_cache()`](#pylimer_tools.utils.cache_utility.load_cache).

#### store(obj: [Any](https://docs.python.org/3/library/typing.html#typing.Any)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Cache the object that was read, see [`do_cache()`](#pylimer_tools.utils.cache_utility.do_cache).

### *class* pylimer_tools.utils.cache_utility.FileFingerprint(states: [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)] | [None](https://docs.python.org/3/builtins/constants.html#None), ...], taken_at_ns: [int](https://docs.python.org/3/builtins/functions.html#int))

Bases: [`NamedTuple`](https://docs.python.org/3/library/typing.html#typing.NamedTuple)

The state of the files a cache entry depends on, at one point in time.

Create new instance of FileFingerprint(states, taken_at_ns)

#### is_current(other: [FileFingerprint](#pylimer_tools.utils.cache_utility.FileFingerprint)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Whether the files are certainly unchanged between this and a later fingerprint.

Files modified just before this fingerprint was taken are treated as changed:
a further modification might not have altered the modification time.

* **Parameters:**
  **other** – The later fingerprint
* **Returns:**
  True if the files are unchanged

#### states *: [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)] | [None](https://docs.python.org/3/builtins/constants.html#None), ...]*

size, modification time, change time and inode; `None` for a missing file

* **Type:**
  Per file

#### taken_at_ns *: [int](https://docs.python.org/3/builtins/functions.html#int)*

When the states were determined, in nanoseconds since the epoch

### pylimer_tools.utils.cache_utility.do_cache(obj: [Any](https://docs.python.org/3/library/typing.html#typing.Any), file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]] | [None](https://docs.python.org/3/builtins/constants.html#None), suffix: [str](https://docs.python.org/3/builtins/stdtypes.html#str), tmp_dir: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None, fingerprint: [FileFingerprint](#pylimer_tools.utils.cache_utility.FileFingerprint) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [None](https://docs.python.org/3/builtins/constants.html#None)

Store the object in the cache.

The cache file is replaced atomically, i.e., concurrent readers see either the
previous or the new content. If the cache cannot be written, a warning is issued.

* **Parameters:**
  * **obj** – The object to cache.
  * **file** – A part of what’s used for the cache’s name. Ideally the file that is read,
    such that its state can be used to check whether the cache must be generated anew.
  * **suffix** – Distinguishes different objects cached for the same file.
  * **tmp_dir** – The directory to store the cache in. By default, a directory
    accessible by the current user only.
  * **fingerprint** – The state of `file` before it was read, see [`get_file_fingerprint()`](#pylimer_tools.utils.cache_utility.get_file_fingerprint).
    Determined now if omitted, which misses modifications made since the file was read.

### pylimer_tools.utils.cache_utility.get_cache_file_name(file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]] | [None](https://docs.python.org/3/builtins/constants.html#None), suffix: [str](https://docs.python.org/3/builtins/stdtypes.html#str), tmp_dir: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [str](https://docs.python.org/3/builtins/stdtypes.html#str)

Get the name and path of a cache file. Internal method.

* **Parameters:**
  * **file** – A part of what’s used for the cache’s name. Ideally the file that is read,
    such that its state can be used to check whether the cache must be generated anew.
  * **suffix** – Distinguishes different objects cached for the same file.
  * **tmp_dir** – The directory of the cache. By default, a directory
    accessible by the current user only.
* **Returns:**
  The path to the cache file.

### pylimer_tools.utils.cache_utility.get_file_fingerprint(file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]] | [None](https://docs.python.org/3/builtins/constants.html#None)) → [FileFingerprint](#pylimer_tools.utils.cache_utility.FileFingerprint)

Determine the current state of the file(s).

Take the fingerprint *before* reading the file, and pass it to [`do_cache()`](#pylimer_tools.utils.cache_utility.do_cache).
Then, a modification of the file while it is read (e.g., by a running simulation)
invalidates the cache.

* **Parameters:**
  **file** – The file(s) to get the fingerprint of
* **Returns:**
  The fingerprint

### pylimer_tools.utils.cache_utility.load_cache(file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]] | [None](https://docs.python.org/3/builtins/constants.html#None), suffix: [str](https://docs.python.org/3/builtins/stdtypes.html#str), disable_warnings: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, tmp_dir: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None, anyway: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [Any](https://docs.python.org/3/library/typing.html#typing.Any)

Load an object from cache, iff the file(s) did not change since the object was cached.

* **Parameters:**
  * **file** – A part of what’s used for the cache’s name. Ideally the file that is read,
    such that its state can be used to check whether the cache must be generated anew.
  * **suffix** – Distinguishes different objects cached for the same file.
  * **disable_warnings** – Whether to disable warnings about missing possibilities to check for changes.
  * **tmp_dir** – The directory to load the cache from. By default, a directory
    accessible by the current user only.
  * **anyway** – Whether to ignore changes of the file(s), and return the cached data anyway,
    as if it were current.
* **Returns:**
  Either the content of the cache, or None if the cache is outdated, unreadable or non-existent.

## pylimer_tools.utils.data_utility module

### pylimer_tools.utils.data_utility.apply_to_numeric_ignore_compat(df: [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)) → [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)

Convert DataFrame columns to numeric when possible.

This preserves the historical behavior of `errors='ignore'` from
`pandas.to_numeric` while remaining compatible with newer pandas versions.

* **Parameters:**
  **df** (*pd.DataFrame*) – DataFrame whose columns should be converted where possible
* **Returns:**
  DataFrame with numeric-like columns converted
* **Return type:**
  pd.DataFrame

### pylimer_tools.utils.data_utility.get_tail(data: T, percentage: [float](https://docs.python.org/3/builtins/functions.html#float) = 0.2, min_n: [int](https://docs.python.org/3/builtins/functions.html#int) = 25, max_percentage: [float](https://docs.python.org/3/builtins/functions.html#float) = 0.5) → T

Extract the last few entries of a list, DataFrame, or Series.

* **Parameters:**
  * **data** ([*list*](https://docs.python.org/3/builtins/stdtypes.html#list) *or* *pd.DataFrame* *or* *pd.Series* *or* *pl.DataFrame* *or* *pl.Series*) – The list, DataFrame, or Series to extract the last few entries from
  * **percentage** ([*float*](https://docs.python.org/3/builtins/functions.html#float)) – The fraction of entries to extract, in [0, 1] (default: 0.2)
  * **min_n** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – The minimum number of entries to extract (default: 25)
  * **max_percentage** ([*float*](https://docs.python.org/3/builtins/functions.html#float)) – The maximum fraction of entries to extract, in [0, 1] (default: 0.5).
    Takes precedence over both `percentage` and `min_n`.
* **Returns:**
  A subset of the input data (of the same type) containing the last entries
  according to the specified criteria
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If a fraction is not in [0, 1], or `min_n` is negative

The function returns a subset with at maximum max_percentage,
at least min_n entries (assuming the initial data is as large),
but ideally percentage many percentage of the last entries.

### pylimer_tools.utils.data_utility.unify_data_stepsizes(data: DataFrameLike, key: [str](https://docs.python.org/3/builtins/stdtypes.html#str), step_size: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, max_expected_step_size: [float](https://docs.python.org/3/builtins/functions.html#float) = 100, tolerance: [float](https://docs.python.org/3/builtins/functions.html#float) = 1e-06) → DataFrameLike

Get a DataFrame where all data points have the same step between the values in column given by key

* **Parameters:**
  * **data** (*pd.DataFrame* *or* *pl.DataFrame*) – The DataFrame to unify the step-size for (pandas or polars DataFrame)
  * **key** ([*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – The column name indicating the column containing the step-nr
  * **step_size** (*Optional* *[*[*float*](https://docs.python.org/3/builtins/functions.html#float) *]*) – The step size to use for filtering (if None, computed automatically)
  * **max_expected_step_size** ([*float*](https://docs.python.org/3/builtins/functions.html#float)) – Used to get a warning if the computed step-size is larger
  * **tolerance** ([*float*](https://docs.python.org/3/builtins/functions.html#float)) – How far a value may be from a multiple of the step size to be kept,
    as a fraction of the step size. Not used if both the values and the step size are integers.
* **Returns:**
  A DataFrame (of the same type as the input) with a consistent step-size
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If `step_size` is negative, or `tolerance` is not in [0, 0.5)

NOTE: this function is rather unstable, as it has a few assumptions:
- steps are modulo stepsize. Breaks e.g. with steps start with 1 and go up by step_size.
- ideal step-size is max step difference. Breaks e.g. if there is one big gap

## pylimer_tools.utils.optimize_dataframe module

Utility functions to reduce the memory usage of a pandas DataFrame.
Particularly useful when dealing with large datasets, e.g. output from long LAMMPS simulation runs.

Heavily inspired by the following sources:
- [https://medium.com/bigdatarepublic/advanced-pandas-optimize-speed-and-memory-a654b53be6c2](https://medium.com/bigdatarepublic/advanced-pandas-optimize-speed-and-memory-a654b53be6c2)
- [https://stackoverflow.com/questions/57531388/how-can-i-reduce-the-memory-of-a-pandas-dataframe](https://stackoverflow.com/questions/57531388/how-can-i-reduce-the-memory-of-a-pandas-dataframe)

### pylimer_tools.utils.optimize_dataframe.reduce_mem_usage(df: [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame), `*`, subset: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None, inplace: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, allow_float32: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, allow_unsigned: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, obj_to_category: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, datetime_features: [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None, print_stats: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)

Convert the columns of a dataframe to data types which need less memory.

By default, all values are preserved exactly: only integers are converted, to the
smallest type of the same signedness that can hold them.
Pandas’ nullable extension types are not changed.

* **Parameters:**
  * **df** (*pd.DataFrame*) – dataframe to reduce
  * **subset** (*Optional* *[**Sequence* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *]* *]*) – subset of columns to convert; all columns if None
  * **inplace** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – whether to modify the dataframe in place, instead of a copy
  * **allow_float32** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – whether to convert float64 to float32, i.e., to round to about 7 digits.
    Columns that would overflow or underflow, and whole numbers that would
    be changed (such as large time steps), are kept as float64.
  * **allow_unsigned** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – whether to convert signed integers to unsigned ones if none is negative.
    Beware: differences of unsigned integers wrap around instead of getting negative.
  * **obj_to_category** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – whether to convert object and string columns to the category dtype,
    if fewer than half of their values are distinct and all have the same type.
    Missing values are unified to NaN.
  * **datetime_features** (*Optional* *[**Sequence* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *]* *]*) – names of columns to parse as datetime
  * **print_stats** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – whether to print memory usage statistics
* **Returns:**
  dataset with the column dtypes adjusted; `df` itself if `inplace`
* **Return type:**
  pd.DataFrame
* **Raises:**
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If the column names are not unique
  * [**KeyError**](https://docs.python.org/3/builtins/exceptions.html#KeyError) – If any column in `subset` is not present in `df`

## pylimer_tools.utils.unit_utility module

Helpers to validate [`pint.Quantity`](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) objects, and to combine quantities
which stem from different unit registries.

### pylimer_tools.utils.unit_utility.convert_to_registry(quantity: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry)) → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Express a quantity in another unit registry.

pint refuses to combine quantities of different registries. This function rebuilds
the quantity from its base units, such that it can be used with those of `ureg`.

* **Parameters:**
  * **quantity** – The quantity to convert
  * **ureg** – The unit registry the result shall belong to
* **Returns:**
  The same physical quantity, belonging to `ureg`. Unchanged if it already does.

### pylimer_tools.utils.unit_utility.validate_quantity(quantity: [Any](https://docs.python.org/3/library/typing.html#typing.Any), dimensionality: [str](https://docs.python.org/3/builtins/stdtypes.html#str), name: [str](https://docs.python.org/3/builtins/stdtypes.html#str), ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Check that a value is a quantity with the expected dimensionality.

* **Parameters:**
  * **quantity** – The value to check
  * **dimensionality** – The expected dimensionality, in pint’s notation, e.g., `"1/[volume]"`
  * **name** – The name of the parameter, for the error message
  * **ureg** – If given, the returned quantity belongs to this unit registry
* **Returns:**
  The quantity
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If the value is not a quantity, or has another dimensionality

## Module contents

The functions of the modules above can also be imported from this package directly.

<a id="module-pylimer_tools.utils"></a>

Utilities to cache, reduce and select data, and to handle physical units.

The names listed here are imported on first access, so that importing this package
does not load pandas or pint.
