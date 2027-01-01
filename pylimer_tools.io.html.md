# pylimer_tools.io package

## Submodules

## pylimer_tools.io.bead_spring_parameter_provider module

### *class* pylimer_tools.io.bead_spring_parameter_provider.ParameterType(\*values)

Bases: [`Enum`](https://docs.python.org/3/library/enum.html#enum.Enum)

Enum for parameter types used in the Parameters class.

#### GAUSSIAN *= 'Gaussian'*

Gaussian chain model parameters for ideal bead-spring polymer chains

#### KG_LJ *= 'Kremer-Grest, Lennard-Jones'*

Kremer-Grest model parameters with Lennard-Jones units

#### KUHN *= 'Kuhn'*

Kuhn segment model parameters

### *class* pylimer_tools.io.bead_spring_parameter_provider.Parameters(data: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict), ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry), name: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '')

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Initialize a Parameters object with polymer-related data.

This constructor initializes a Parameters object with a dictionary of polymer-related
quantities, a unit registry for unit conversions, and an optional name.

* **Parameters:**
  * **data** ([*dict*](https://docs.python.org/3/builtins/stdtypes.html#dict)) – A dictionary containing polymer-related quantities. Each value must be
    a Pint Quantity object. It must include the keys “Mw”, “<b>”, “rho” and “<b^2>”.
    Depending on the parametrization, additional parameters such as “R02”, “kb” and
    “C_inf” may also be included. If “R02” is not provided, it is set to the value
    of “<b^2>”; “kb” defaults to the Boltzmann constant, and “C_inf” to 1.0.
    “distance_units” must have magnitude 1; define a unit for other lengths.
  * **ureg** (*UnitRegistry*) – A Pint UnitRegistry used for unit conversions within the class.
  * **name** ([*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – An optional name for this set of parameters.
* **Raises:**
  * [**TypeError**](https://docs.python.org/3/builtins/exceptions.html#TypeError) – If any value in the data dictionary is not a Quantity object.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If any required parameter is missing, has invalid dimensions,
    or if the magnitude of “distance_units” is not 1.

#### get(name: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Returns the Quantity associated with the given parameter.

#### get_base_distance_units() → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

#### get_bead_density() → [float](https://docs.python.org/3/builtins/functions.html#float)

Returns the number of segments/beads per unit volume of this particular parameter set.

#### get_entanglement_density(g_e: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Returns the number of entanglements per unit volume of this particular parameter set.

Parameters:
- g_e: the entanglement modulus

#### get_fb_stress_conversion() → [float](https://docs.python.org/3/builtins/functions.html#float)

#### get_gamma_conversion_factor() → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

Returns the conversion factor for shear modulus from the gamma factors
used in the force balance method to MPa.

Apply as:

```python
shear_modulus = gamma_conversion_factor * sum(gamma_factors) / universe.get_volume()
```

where gamma_factors are the gamma factors calculated from the force balance method,
using the appropriate b02, which can be obtained from the parameters as such:

```python
b02 = params.get("R02").to(params.get("distance_units") ** 2).magnitude
```

#### get_kappa() → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity)

#### get_name() → [str](https://docs.python.org/3/builtins/stdtypes.html#str)

#### get_sampling_cutoff() → [float](https://docs.python.org/3/builtins/functions.html#float)

#### get_unit_registry() → [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry)

### pylimer_tools.io.bead_spring_parameter_provider.assemble_gaussian_parameters_from_kuhn(ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry), kuhn_length: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), kuhn_mass: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), density: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), entanglement_modulus: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), characteristic_ratio: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity), temperature: [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, name: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '') → [Parameters](#pylimer_tools.io.bead_spring_parameter_provider.Parameters)

Assembles a Parameters object from Kuhn length, mass, density, entanglement modulus, and an optional temperature.

Parameters:
- ureg (UnitRegistry): A Pint UnitRegistry instance for unit conversion.
- kuhn_length (Quantity): The Kuhn length of the polymer chain.
- kuhn_mass (Quantity): The Kuhn mass of the polymer chain.
- density (Quantity): The density of the polymer solution.
- entanglement_modulus (Quantity): The entanglement modulus of the polymer.
- characteristic_ratio (Quantity): The characteristic ratio of the polymer.
- temperature (Quantity, optional): The temperature of the polymer solution. Defaults to 298 Kelvin.
- name (str, optional): An optional name for this set of parameters. Defaults to an empty string.

Returns:
- Parameters: A Parameters object containing the calculated parameters.

Raises:
- ValueError: If any input quantity has incompatible physical dimensions.

### pylimer_tools.io.bead_spring_parameter_provider.get_gaussian_parameters_for_polymer(polymer_name: [str](https://docs.python.org/3/builtins/stdtypes.html#str), ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [Parameters](#pylimer_tools.io.bead_spring_parameter_provider.Parameters)

Returns a Parameters object containing
the parameters for a Gaussian chain model,
(the ideal bead-spring polymer chain model)
for the specified polymer.

### pylimer_tools.io.bead_spring_parameter_provider.get_kg_lj_parameters_for_polymer(polymer_name: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [Parameters](#pylimer_tools.io.bead_spring_parameter_provider.Parameters)

Returns a Parameters object containing
the parameters for a Kremer-Grest model with Lennard-Jones units
for the specified polymer.

### pylimer_tools.io.bead_spring_parameter_provider.get_kuhn_parameters_for_polymer(polymer_name: [str](https://docs.python.org/3/builtins/stdtypes.html#str), ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [Parameters](#pylimer_tools.io.bead_spring_parameter_provider.Parameters)

Returns a Parameters object containing
the parameters for a Kuhn segment model
for the specified polymer.

### pylimer_tools.io.bead_spring_parameter_provider.get_parameters_for_polymer(polymer_name: [str](https://docs.python.org/3/builtins/stdtypes.html#str), parameter_type: [ParameterType](#pylimer_tools.io.bead_spring_parameter_provider.ParameterType)) → [Parameters](#pylimer_tools.io.bead_spring_parameter_provider.Parameters)

Returns a Parameters object for the specified polymer and parameter type.

### pylimer_tools.io.bead_spring_parameter_provider.get_supported_polymer_names() → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]

Returns a list of supported polymer names based on the Everaers et al. data.

## pylimer_tools.io.extract_thermo_data module

### pylimer_tools.io.extract_thermo_data.detect_headers(file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], max_nr_of_lines_to_read: [int](https://docs.python.org/3/builtins/functions.html#int) = 1500, use_cache: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]

Read max_nr_of_lines_to_read lines from the given file and return all possible header lines.

Some assumptions are made regarding the columns, e.g., that 75% of them start with a character.

* **Parameters:**
  * **file** (*PathLike*) – The file to search for header lines
  * **max_nr_of_lines_to_read** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – The number of lines to read in search for header lines.
    Use a negative number to read the whole file.
  * **use_cache** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – Whether to read the result from cache or not.
    The cache is not read if the file changed meanwhile.
* **Returns:**
  List of detected header lines
* **Return type:**
  List[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]

### pylimer_tools.io.extract_thermo_data.extract_thermo_params(file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], header: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [None](https://docs.python.org/3/builtins/constants.html#None) = 'Step Temp E_pair E_mol TotEng Press', texts_to_read: [int](https://docs.python.org/3/builtins/functions.html#int) = 50, min_line_len: [int](https://docs.python.org/3/builtins/functions.html#int) = 5, use_cache: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True, lines_to_read_to_detect_header: [int](https://docs.python.org/3/builtins/functions.html#int) = 100000, lines_to_read_till_header: [float](https://docs.python.org/3/builtins/functions.html#float) = -1) → [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)

Extract the thermodynamic outputs produced for this simulation,
i.e., in LAMMPS, by the thermo command.

In particular, this function can handle log files,
handle sections with different columns,
and handles skipping over warnings as well as broken lines.

Note: The header parameter can be an array — make sure to pay attention
when reading a file with different header sections in them.

* **Parameters:**
  * **file** ([*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – The file path to the file to read from
  * **header** (*Union* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *,* *List* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *]* *,* *None* *]*) – The header of the CSV (where to start reading at).
    Can be a string, a list of strings, or None if you want to try the detection.
  * **texts_to_read** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – The number of times to expect the header
  * **min_line_len** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – The minimal length of a line to be accepted as data
  * **use_cache** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – Whether to read from the cache or not (though it will be written anyway).
    The cache is not read if the file changed meanwhile.
  * **lines_to_read_to_detect_header** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – The number of lines to read when trying to detect headers
  * **lines_to_read_till_header** ([*float*](https://docs.python.org/3/builtins/functions.html#float)) – The number of lines that are acceptable to skip
    until a header should have been found.
    This is useful for (a) finding the header, and
    (b) exit early if you are unsure about the header(s)
* **Returns:**
  The thermodynamic parameters
* **Return type:**
  pd.DataFrame

### pylimer_tools.io.extract_thermo_data.get_thermo_cache_name_suffix(header: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)] | [None](https://docs.python.org/3/builtins/constants.html#None) = 'Step Temp E_pair E_mol TotEng Press', texts_to_read: [float](https://docs.python.org/3/builtins/functions.html#float) = 50, min_line_len: [float](https://docs.python.org/3/builtins/functions.html#float) = 5) → [str](https://docs.python.org/3/builtins/stdtypes.html#str)

Compose a cache file suffix in such a way, that it distinguishes different thermo reader parameters.

* **Parameters:**
  * **header** (*Union* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *,* *List* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *]* *,* *None* *]*) – The header of the CSV (where to start reading at)
  * **texts_to_read** ([*float*](https://docs.python.org/3/builtins/functions.html#float)) – The number of times to expect the header
  * **min_line_len** ([*float*](https://docs.python.org/3/builtins/functions.html#float)) – The minimal length of a line to be accepted as data
* **Returns:**
  A string to be used as cache file suffix
* **Return type:**
  [str](https://docs.python.org/3/builtins/stdtypes.html#str)

### pylimer_tools.io.extract_thermo_data.read_multi_section_separated_value_file(file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], separator: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, use_cache: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True, comment: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, skip_err: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)

Reads a file with multiple sections that have different headers throughout the file.

This function handles files with multiple data sections that may have different column structures.
It automatically detects the separator if not specified and combines all sections into a single DataFrame.

* **Parameters:**
  * **file** (*PathLike*) – Path to the file to read
  * **separator** (*Optional* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *]*) – Character used to separate values in the file (auto-detected if None)
  * **use_cache** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – Whether to use cached results if available
  * **comment** (*Optional* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *]*) – Character indicating the start of comments (e.g., “#”)
  * **skip_err** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – Whether to skip errors when processing sections
* **Returns:**
  Combined DataFrame containing all data from the file
* **Return type:**
  pd.DataFrame

#### NOTE
Particularly useful for reading output files from the DPDSimulator or other
multi-section files where the structure may change between sections.

### pylimer_tools.io.extract_thermo_data.read_one_group(fp: [IO](https://docs.python.org/3/library/typing.html#typing.IO)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], header: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], min_line_len: [int](https://docs.python.org/3/builtins/functions.html#int) = 4, additional_lines_skip: [int](https://docs.python.org/3/builtins/functions.html#int) = 0, lines_to_read_till_header: [float](https://docs.python.org/3/builtins/functions.html#float) = 1000.0) → [StringIO](https://docs.python.org/3/library/io.html#io.StringIO) | [None](https://docs.python.org/3/builtins/constants.html#None)

Read one group of csv lines from the file.

* **Parameters:**
  * **fp** (*IO* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *]*) – The file pointer to the file to read from
  * **header** (*Union* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *,* *List* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *]* *]*) – The header of the CSV (where to start reading at)
  * **min_line_len** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – The minimal length of a line to be accepted as data
  * **additional_lines_skip** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – Number of lines to skip after reading the header
  * **lines_to_read_till_header** ([*float*](https://docs.python.org/3/builtins/functions.html#float)) – Maximum number of lines to read until finding the header
* **Returns:**
  An in-memory StringIO CSV buffer, or None if no data was read
* **Return type:**
  Optional[[io.StringIO](https://docs.python.org/3/library/io.html#io.StringIO)]

## pylimer_tools.io.polymer_data module

Lightweight data loader for polymer properties.

This module provides functionality to load polymer properties data
without requiring pandas or openpyxl as runtime dependencies.

### *class* pylimer_tools.io.polymer_data.PolymerData(data_dict: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [Any](https://docs.python.org/3/library/typing.html#typing.Any)])

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

A lightweight container for polymer property data that mimics
the basic functionality needed from pandas DataFrame/Series.

Initialize with polymer property dictionary.

#### \_\_getattr_\_(name: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [Any](https://docs.python.org/3/library/typing.html#typing.Any)

Allow attribute-style access to properties.

#### \_\_getitem_\_(key: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [Any](https://docs.python.org/3/library/typing.html#typing.Any)

Allow dictionary-style access to properties.

#### get(key: [str](https://docs.python.org/3/builtins/stdtypes.html#str), default: [Any](https://docs.python.org/3/library/typing.html#typing.Any) = None) → [Any](https://docs.python.org/3/library/typing.html#typing.Any)

Get property value with optional default.

#### to_dict() → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [Any](https://docs.python.org/3/library/typing.html#typing.Any)]

Convert to dictionary.

### *class* pylimer_tools.io.polymer_data.PolymerDataFrame(polymers: [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [Any](https://docs.python.org/3/library/typing.html#typing.Any)]], columns: [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)])

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

A lightweight container that mimics the basic DataFrame functionality
needed for polymer properties data.

Initialize with list of polymer dictionaries and column names.

#### \_\_getitem_\_(key: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[Any](https://docs.python.org/3/library/typing.html#typing.Any)]

#### \_\_getitem_\_(key: [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]) → [PolymerDataFrame](#pylimer_tools.io.polymer_data.PolymerDataFrame)

#### \_\_getitem_\_(key: [slice](https://docs.python.org/3/builtins/functions.html#slice)) → [PolymerDataFrame](#pylimer_tools.io.polymer_data.PolymerDataFrame)

#### \_\_getitem_\_(key: [int](https://docs.python.org/3/builtins/functions.html#int)) → [PolymerData](#pylimer_tools.io.polymer_data.PolymerData)

Access columns by name or list of names, or rows by integer index or slice.

#### \_\_len_\_() → [int](https://docs.python.org/3/builtins/functions.html#int)

Get number of polymers.

#### \_\_repr_\_() → [str](https://docs.python.org/3/builtins/stdtypes.html#str)

String representation similar to pandas DataFrame.

#### *property* columns *: [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]*

Get column names.

#### head(n: [int](https://docs.python.org/3/builtins/functions.html#int) = 5) → [PolymerDataFrame](#pylimer_tools.io.polymer_data.PolymerDataFrame)

Get first n rows.

#### *property* index *: [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[int](https://docs.python.org/3/builtins/functions.html#int)]*

Get index (row numbers).

#### iterrows() → [Iterator](https://docs.python.org/3/library/collections.abc.html#collections.abc.Iterator)[[tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[int](https://docs.python.org/3/builtins/functions.html#int), [PolymerData](#pylimer_tools.io.polymer_data.PolymerData)]]

Iterate over DataFrame rows as (index, Series) pairs.

This mimics pandas.DataFrame.iterrows() behavior.

#### itertuples(index: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True, name: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = 'Pandas') → [Iterator](https://docs.python.org/3/library/collections.abc.html#collections.abc.Iterator)[[tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[Any](https://docs.python.org/3/library/typing.html#typing.Any), ...]]

Iterate over DataFrame rows as named tuples.

This mimics pandas.DataFrame.itertuples() behavior.

#### query(expr: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [PolymerDataFrame](#pylimer_tools.io.polymer_data.PolymerDataFrame)

Simple query functionality. Only supports single equality comparisons.
Quoted values are compared as strings, unquoted ones as numbers if possible.
Example: df.query(“name == ‘PS’”)

* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If the query expression uses unsupported operators or syntax,
  or refers to an unknown column.

#### *property* shape *: [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)*

Get shape as (rows, columns).

#### tail(n: [int](https://docs.python.org/3/builtins/functions.html#int) = 5) → [PolymerDataFrame](#pylimer_tools.io.polymer_data.PolymerDataFrame)

Get last n rows.

#### unique(column: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[Any](https://docs.python.org/3/library/typing.html#typing.Any)]

Get sorted unique non-null values from a column.

### pylimer_tools.io.polymer_data.get_available_polymers() → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]

List all available polymers for which we have LJ unit conversions.

* **Returns:**
  List of polymer names
* **Return type:**
  List[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]

### pylimer_tools.io.polymer_data.get_polymer_by_name(polymer_name: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [PolymerData](#pylimer_tools.io.polymer_data.PolymerData)

Get polymer data by name with fuzzy matching.

* **Parameters:**
  **polymer_name** ([*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – Name of the polymer to find
* **Returns:**
  Polymer data object
* **Return type:**
  [PolymerData](#pylimer_tools.io.polymer_data.PolymerData)
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If polymer not found

### pylimer_tools.io.polymer_data.load_everaers_et_al_data() → [PolymerDataFrame](#pylimer_tools.io.polymer_data.PolymerDataFrame)

Load the Everaers et al. (2020) unit properties data from JSON.

This replaces the pandas.read_excel() functionality with a lightweight
JSON-based approach that doesn’t require external dependencies.

* **Returns:**
  PolymerDataFrame containing polymer properties
* **Return type:**
  [PolymerDataFrame](#pylimer_tools.io.polymer_data.PolymerDataFrame)

## pylimer_tools.io.read_pylimer_tools_output_file module

This module provides a few functions to read output from pylimer_tools_cpp’s simulators.

### pylimer_tools.io.read_pylimer_tools_output_file.read_avg_file(filename: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]) → [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)

Read an averages-output file from one of the simulators shipped with pylimer_tools.

This function parses the output file format used by pylimer_tools_cpp simulators,
handling multiple data sections and converting them to a pandas DataFrame.
The function also caches results to improve performance on subsequent reads.

* **Parameters:**
  **filename** (*PathLike*) – Path to the averages file to read
* **Returns:**
  DataFrame containing the parsed averages data, grouped by OutputStep if present
* **Return type:**
  pd.DataFrame
* **Note:**
  The function automatically filters out lines containing non-finite tokens
  (`nan`, `-nan`, `+nan`, `inf`, `-inf`, `+inf`),
  null characters, fewer than 3 columns (2, if the file has only 2),
  or mismatched column counts.
* **Note:**
  If an `OutputStep` column is present, the returned DataFrame is grouped
  by `OutputStep`, keeping only the last entry for each step.

## pylimer_tools.io.read_lammps_output_file module

This module provides a few functions to read LAMMPS’ output files, including:

- log files (thermo output)
- dump files (focusing on the coordinates of atoms)
- data files (the LAMMPS structure)
- averaged data (from `fix ave/time...` or `fix ave/hist...`)
- correlation data (from `fix ave/correlate/...`)

### pylimer_tools.io.read_lammps_output_file.read_averages_file(filepath: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], use_cache: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True, sep: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '\\\\s+') → [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)

Read a file written by a fix ave/time command.

Uses pandas’ read_csv after detecting the columns.

Important assumption: The first 2 or 3 lines in the file are:
: - comment,
  - then one header indicating the columns,
  - and then either data or potentially a second header, if it is a sectioned file (e.g., from a fix ave/time … vector)

* **Parameters:**
  * **filepath** (*PathLike*) – Path to the averages file
  * **use_cache** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – Whether to use the cache to speed up reading & writing
  * **sep** ([*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – Delimiter used in the file (default is any whitespace)
* **Returns:**
  DataFrame containing the parsed average data
* **Return type:**
  pd.DataFrame
* **Raises:**
  [**FileNotFoundError**](https://docs.python.org/3/builtins/exceptions.html#FileNotFoundError) – If the averages file does not exist

### pylimer_tools.io.read_lammps_output_file.read_correlation_file(filepath: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], group_key: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = 'Timestep', use_cache: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)

Read a file written by a fix ave/correlate{/long} command.

* **Parameters:**
  * **filepath** (*PathLike*) – Path to the correlation file
  * **group_key** ([*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – The key that denotes a new section
  * **use_cache** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – Whether to use the cache to speed up reading & writing
* **Returns:**
  DataFrame containing the correlation data. Use the group_key with
  the DataFrame’s groupby() to restore the original sections.
* **Return type:**
  pd.DataFrame
* **Raises:**
  [**FileNotFoundError**](https://docs.python.org/3/builtins/exceptions.html#FileNotFoundError) – If the correlation file does not exist

### pylimer_tools.io.read_lammps_output_file.read_data_file(structure_file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], atom_style: [AtomStyle](api/pylimer_tools_cpp.AtomStyle.html.md#pylimer_tools_cpp.AtomStyle) | [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[AtomStyle](api/pylimer_tools_cpp.AtomStyle.html.md#pylimer_tools_cpp.AtomStyle)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)

Read a file with LAMMPS’ data type of structure into a Universe.

* **Parameters:**
  * **structure_file** (*PathLike*) – Path to the structure file
  * **atom_style** (*Optional* *[*[*AtomStyle*](api/pylimer_tools_cpp.AtomStyle.html.md#pylimer_tools_cpp.AtomStyle) *|* *Sequence* *[*[*AtomStyle*](api/pylimer_tools_cpp.AtomStyle.html.md#pylimer_tools_cpp.AtomStyle) *]* *]*) – The atom style(s) in the structure file (defaults to AtomStyle.ANGLE if None)
* **Returns:**
  Universe object representing the molecular structure
* **Return type:**
  [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)
* **Raises:**
  [**FileNotFoundError**](https://docs.python.org/3/builtins/exceptions.html#FileNotFoundError) – If the structure file does not exist

### pylimer_tools.io.read_lammps_output_file.read_dump_file(data_file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], dump_file: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], atom_style: [AtomStyle](api/pylimer_tools_cpp.AtomStyle.html.md#pylimer_tools_cpp.AtomStyle) | [Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[AtomStyle](api/pylimer_tools_cpp.AtomStyle.html.md#pylimer_tools_cpp.AtomStyle)] | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [UniverseSequence](api/pylimer_tools_cpp.UniverseSequence.html.md#pylimer_tools_cpp.UniverseSequence)

Read a file with LAMMPS’ dump of snapshots of structures into a Universe.

* **Parameters:**
  * **data_file** (*PathLike*) – Path to the LAMMPS data file containing structure information
  * **dump_file** (*PathLike*) – Path to the LAMMPS dump file containing trajectory information
  * **atom_style** (*Optional* *[*[*AtomStyle*](api/pylimer_tools_cpp.AtomStyle.html.md#pylimer_tools_cpp.AtomStyle) *|* *Sequence* *[*[*AtomStyle*](api/pylimer_tools_cpp.AtomStyle.html.md#pylimer_tools_cpp.AtomStyle) *]* *]*) – The atom style(s) used in the data file
* **Returns:**
  Sequence of Universe objects representing the trajectory
* **Return type:**
  [UniverseSequence](api/pylimer_tools_cpp.UniverseSequence.html.md#pylimer_tools_cpp.UniverseSequence)

### pylimer_tools.io.read_lammps_output_file.read_histogram_file(filepath: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], use_cache: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)

Read a file written by fix ave/hist or similar.

This is a wrapper around read_sectioned_averages_file for histogram data.

* **Parameters:**
  * **filepath** (*PathLike*) – Path to the histogram file
  * **use_cache** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – Whether to use the cache to speed up reading & writing
* **Returns:**
  DataFrame containing the parsed histogram data
* **Return type:**
  pd.DataFrame
* **See:**
  [`read_sectioned_averages_file()`](#pylimer_tools.io.read_lammps_output_file.read_sectioned_averages_file)

### pylimer_tools.io.read_lammps_output_file.read_log_file(filepath: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], lines_to_read_to_detect_header: [int](https://docs.python.org/3/builtins/functions.html#int) = 500000) → [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)

Read a LAMMPS’ log (thermo output) file.

* **Parameters:**
  * **filepath** (*PathLike*) – Path to the LAMMPS log file
  * **lines_to_read_to_detect_header** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – Maximum number of lines to read when detecting the header
* **Returns:**
  DataFrame containing the parsed thermo data
* **Return type:**
  pd.DataFrame

### pylimer_tools.io.read_lammps_output_file.read_sectioned_averages_file(filepath: [str](https://docs.python.org/3/builtins/stdtypes.html#str) | [PathLike](https://docs.python.org/3/library/os.html#os.PathLike)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)], use_cache: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)

Read a file written by a fix ave/time command with multiple sections.

Use the section delimiter columns together with pandas’ groupby()
to restore the original sections.

* **Parameters:**
  * **filepath** (*PathLike*) – Path to the sectioned averages file
  * **use_cache** ([*bool*](https://docs.python.org/3/builtins/functions.html#bool)) – Whether to use the cache to speed up reading & writing
* **Returns:**
  DataFrame containing the parsed sectioned data
* **Return type:**
  pd.DataFrame
* **Raises:**
  * [**FileNotFoundError**](https://docs.python.org/3/builtins/exceptions.html#FileNotFoundError) – If the file does not exist
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If the file format is not recognized as a proper sectioned averages file

## pylimer_tools.io.unit_styles module

### *class* pylimer_tools.io.unit_styles.UnitStyle(unit_configuration: [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [Any](https://docs.python.org/3/library/typing.html#typing.Any)], ureg: [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry))

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

UnitStyle: a collection of units of a particular LAMMPS unit style,
but in SI units
(i.e.: use this to convert your LAMMPS output data to SI units).

Example usage:

```python
unit_style_factory = UnitStyleFactory()
unit_style = unit_style_factory.get_unit_style(
    "lj", polymer="pdms", warning=False, accept_mol=True)

# multiply with the following factor to convert LJ stress to SI units,
# namely MPa in this example:
lj_stress_to_si_conversion_factor = (1.*unit_style.pressure).to("MPa").magnitude
```

Initialize a UnitStyle object.

* **Parameters:**
  * **unit_configuration** (*Dict* *[*[*str*](https://docs.python.org/3/builtins/stdtypes.html#str) *,* *Any* *]*) – Dictionary containing unit definitions
  * **ureg** (*UnitRegistry*) – Pint unit registry to use for unit conversions

#### \_\_getattr_\_(property: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [Unit](https://pint.readthedocs.io/en/stable/api/base.html#pint.Unit)

Shorthand access for [`get_base_unit_of()`](#pylimer_tools.io.unit_styles.UnitStyle.get_base_unit_of).

* **Parameters:**
  **property** ([*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – The property name to get the unit for
* **Returns:**
  The unit object for the requested property
* **Return type:**
  [pint.Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [pint.Unit](https://pint.readthedocs.io/en/stable/api/base.html#pint.Unit)

Example usage:

```python
units = get_unit_style("lj")
mass_with_units = mass_in_lj * units.mass
```

#### get_base_unit_of(property: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [Unit](https://pint.readthedocs.io/en/stable/api/base.html#pint.Unit)

Returns the conversion factor from the unit style to SI units.

* **Parameters:**
  **property** ([*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – The property name to get the unit for (e.g., “mass”, “distance”)
* **Returns:**
  The unit object for the requested property
* **Return type:**
  [pint.Quantity](https://pint.readthedocs.io/en/stable/api/base.html#pint.Quantity) | [pint.Unit](https://pint.readthedocs.io/en/stable/api/base.html#pint.Unit)

Example usage:

```python
units = get_unit_style("lj")
mass_in_si = mass_in_lj * units.get_base_unit_of("mass")
```

#### get_underlying_unit_registry() → [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry)

Get the underlying Pint unit registry.

* **Returns:**
  The unit registry used by this UnitStyle
* **Return type:**
  UnitRegistry

### *class* pylimer_tools.io.unit_styles.UnitStyleFactory

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

This is a factory to get multiple instances of different
[`UnitStyle`](#pylimer_tools.io.unit_styles.UnitStyle)
using the same UnitRegistry, such that they are compatible.

Initialize the UnitStyleFactory with a new UnitRegistry.

#### get_available_polymers() → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]

List all available polymers for which we have lj unit conversions.

* **Returns:**
  List of polymer names
* **Return type:**
  List[[str](https://docs.python.org/3/builtins/stdtypes.html#str)]

#### get_everaers_et_al_data() → [PolymerDataFrame](#pylimer_tools.io.polymer_data.PolymerDataFrame)

Load the Everaers et al. (2020) unit properties data.

* **Returns:**
  PolymerDataFrame containing polymer properties from Everaers et al.
* **Return type:**
  [PolymerDataFrame](#pylimer_tools.io.polymer_data.PolymerDataFrame)

#### get_unit_registry() → [UnitRegistry](https://pint.readthedocs.io/en/stable/api/base.html#pint.UnitRegistry)

Get the underlying unit registry.

* **Returns:**
  The unit registry used by this factory
* **Return type:**
  UnitRegistry

#### get_unit_style(unit_type: [UnitStyleType](#pylimer_tools.io.unit_styles.UnitStyleType) | [str](https://docs.python.org/3/builtins/stdtypes.html#str), dimension: [int](https://docs.python.org/3/builtins/functions.html#int) = 3, \*\*kwargs: [Any](https://docs.python.org/3/library/typing.html#typing.Any)) → [UnitStyle](#pylimer_tools.io.unit_styles.UnitStyle)

Get a UnitStyle instance corresponding to the unit system requested.

* **Parameters:**
  * **unit_type** ([*UnitStyleType*](#pylimer_tools.io.unit_styles.UnitStyleType) *|* [*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – The unit type, e.g. [`UnitStyleType.LJ`](#pylimer_tools.io.unit_styles.UnitStyleType.LJ) / “lj”, “nano”, “real”, “si”, etc.
  * **dimension** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – The dimension of the box
  * **kwargs** ([*dict*](https://docs.python.org/3/builtins/stdtypes.html#dict)) – Additional arguments required for certain unit styles
* **Returns:**
  A UnitStyle object for the requested unit system
* **Return type:**
  [UnitStyle](#pylimer_tools.io.unit_styles.UnitStyle)
* **Raises:**
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If required parameters are missing
  * [**NotImplementedError**](https://docs.python.org/3/builtins/exceptions.html#NotImplementedError) – If the requested unit type is not implemented

For LJ units, you must specify the polymer using the polymer parameter.

#### SEE ALSO
[https://docs.lammps.org/units.html](https://docs.lammps.org/units.html)

#### WARNING
Please check the source code of this function to see
whether the units you need are correctly implemented

### *class* pylimer_tools.io.unit_styles.UnitStyleType(\*values)

Bases: [`str`](https://docs.python.org/3/builtins/stdtypes.html#str), [`Enum`](https://docs.python.org/3/library/enum.html#enum.Enum)

Supported LAMMPS unit styles.

#### LJ *= 'lj'*

#### METAL *= 'metal'*

#### NANO *= 'nano'*

#### REAL *= 'real'*

#### SI *= 'si'*

### pylimer_tools.io.unit_styles.parse_unit_style_type(unit_type: [UnitStyleType](#pylimer_tools.io.unit_styles.UnitStyleType) | [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [UnitStyleType](#pylimer_tools.io.unit_styles.UnitStyleType)

Parse a unit style identifier into a [`UnitStyleType`](#pylimer_tools.io.unit_styles.UnitStyleType) enum value.

* **Parameters:**
  **unit_type** ([*UnitStyleType*](#pylimer_tools.io.unit_styles.UnitStyleType) *|* [*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – Unit style enum member or name (e.g., `"lj"`, `"nano"`, `"real"`, `"metal"`, `"si"`).
* **Returns:**
  Parsed unit style enum value.
* **Return type:**
  [UnitStyleType](#pylimer_tools.io.unit_styles.UnitStyleType)
* **Raises:**
  * [**TypeError**](https://docs.python.org/3/builtins/exceptions.html#TypeError) – If `unit_type` is not a [`UnitStyleType`](#pylimer_tools.io.unit_styles.UnitStyleType) or `str`.
  * [**NotImplementedError**](https://docs.python.org/3/builtins/exceptions.html#NotImplementedError) – If the requested unit style is not implemented.

## Module contents

This module contains various utility functions for working with
LAMMPS and pylimer_tools in- and output files.
