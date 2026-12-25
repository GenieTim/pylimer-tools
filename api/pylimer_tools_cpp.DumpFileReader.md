# DumpFileReader

### *class* pylimer_tools_cpp.DumpFileReader(self: [pylimer_tools_cpp.DumpFileReader](#pylimer_tools_cpp.DumpFileReader), path_of_file_to_read: [str](https://docs.python.org/3/builtins/stdtypes.html#str))

Bases: `pybind11_object`

A reader for LAMMPS’s dump files.

Initialize the dump file reader.

* **Parameters:**
  **path_of_file_to_read** – Path to the dump file to read

### Methods Summary

| [`forget_at`](#pylimer_tools_cpp.DumpFileReader.forget_at)(self, frame_index)                  | Evict cached parsed data for the specified frame to free memory.                                         |
|------------------------------------------------------------------------------------------------|----------------------------------------------------------------------------------------------------------|
| [`get_length`](#pylimer_tools_cpp.DumpFileReader.get_length)(self)                              | Get the number of sections (time-steps) in the file.                                                     |
| [`get_numeric_values_for_at`](#pylimer_tools_cpp.DumpFileReader.get_numeric_values_for_at)(\*args, \*\*kwargs) | Overloaded function.                                                                                     |
| [`get_string_values_for_at`](#pylimer_tools_cpp.DumpFileReader.get_string_values_for_at)(\*args, \*\*kwargs)  | Overloaded function.                                                                                     |
| [`has_key`](#pylimer_tools_cpp.DumpFileReader.has_key)(self, header_key)                     | Check whether the read section metadata contains the specified header.                                   |
| [`is_compressed_file`](#pylimer_tools_cpp.DumpFileReader.is_compressed_file)(self)                      | Check whether the opened dump file is compressed (.gz or .zst).                                          |
| [`key_has_column`](#pylimer_tools_cpp.DumpFileReader.key_has_column)(self, header_key, column_name) | Check whether the specified header defines the given column name.                                        |
| [`key_has_directional_column`](#pylimer_tools_cpp.DumpFileReader.key_has_directional_column)(self, header_key)  | Check whether the header of the first section has all the three columns {dir_prefix}{x|y|z}{dir_suffix}. |
| [`read`](#pylimer_tools_cpp.DumpFileReader.read)(self)                                    | Read the whole file.                                                                                     |

### Methods Documentation

#### forget_at(self: [pylimer_tools_cpp.DumpFileReader](#pylimer_tools_cpp.DumpFileReader), frame_index: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Evict cached parsed data for the specified frame to free memory.

* **Parameters:**
  **frame_index** – Zero-based index of the frame to evict

#### get_length(self: [pylimer_tools_cpp.DumpFileReader](#pylimer_tools_cpp.DumpFileReader)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the number of sections (time-steps) in the file.

* **Returns:**
  Number of timesteps/sections in the dump file

#### get_numeric_values_for_at(\*args, \*\*kwargs)

Overloaded function.

1. get_numeric_values_for_at(self: pylimer_tools_cpp.DumpFileReader, frame_index: typing.SupportsInt | typing.SupportsIndex, header_key: str, column_name: str) -> list[float]
   > Get numeric values for a named column in a section of the specified frame.
   > * **param frame_index:**
   >   Zero-based index of the frame/timestep to query
   > * **param header_key:**
   >   Normalized name of the header section to query (e.g., “ATOMS”)
   > * **param column_name:**
   >   Name of the column within the header (e.g., “x”, “KE”)
   > * **return:**
   >   List of floating-point values for the specified frame, header, and column
2. get_numeric_values_for_at(self: pylimer_tools_cpp.DumpFileReader, frame_index: typing.SupportsInt | typing.SupportsIndex, header_key: str, column_index: typing.SupportsInt | typing.SupportsIndex) -> list[float]
   > Get numeric values for a zero-based column index in a section of the specified frame
   > (for example, column `0` of `"TIMESTEP"`, `"NUMBER OF ATOMS"`, or `"BOX BOUNDS"`).
   > * **param frame_index:**
   >   Zero-based index of the frame/timestep to query
   > * **param header_key:**
   >   Normalized name of the header section to query
   > * **param column_index:**
   >   Zero-based token index within each row of the section
   > * **return:**
   >   List of floating-point values for the specified frame, header, and column index

#### get_string_values_for_at(\*args, \*\*kwargs)

Overloaded function.

1. get_string_values_for_at(self: pylimer_tools_cpp.DumpFileReader, frame_index: typing.SupportsInt | typing.SupportsIndex, header_key: str, column_name: str) -> list[str]
   > Get string values for a named column in a section of the specified frame.
   > * **param frame_index:**
   >   Zero-based index of the frame/timestep to query
   > * **param header_key:**
   >   Normalized name of the header section to query (e.g., “ATOMS”)
   > * **param column_name:**
   >   Name of the column within the header (e.g., “id”, “KE”)
   > * **return:**
   >   List of string values for the specified frame, header, and column
2. get_string_values_for_at(self: pylimer_tools_cpp.DumpFileReader, frame_index: typing.SupportsInt | typing.SupportsIndex, header_key: str, column_index: typing.SupportsInt | typing.SupportsIndex) -> list[str]
   > Get string values for a zero-based column index in a section of the specified frame
   > (for example, column `0` of `"TIMESTEP"`, `"NUMBER OF ATOMS"`, or `"BOX BOUNDS"`).
   > * **param frame_index:**
   >   Zero-based index of the frame/timestep to query
   > * **param header_key:**
   >   Normalized name of the header section to query
   > * **param column_index:**
   >   Zero-based token index within each row of the section
   > * **return:**
   >   List of string values for the specified frame, header, and column index

#### has_key(self: [pylimer_tools_cpp.DumpFileReader](#pylimer_tools_cpp.DumpFileReader), header_key: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the read section metadata contains the specified header.

* **Parameters:**
  **header_key** – Normalized name of the header to check for
* **Returns:**
  True if the header exists

#### is_compressed_file(self: [pylimer_tools_cpp.DumpFileReader](#pylimer_tools_cpp.DumpFileReader)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the opened dump file is compressed (.gz or .zst).

* **Returns:**
  True if the dump file uses gzip or zstd compression

#### key_has_column(self: [pylimer_tools_cpp.DumpFileReader](#pylimer_tools_cpp.DumpFileReader), header_key: [str](https://docs.python.org/3/builtins/stdtypes.html#str), column_name: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the specified header defines the given column name.

* **Parameters:**
  * **header_key** – Normalized name of the header section to check
  * **column_name** – Name of the column to look for
* **Returns:**
  True if the column exists in the specified header

#### key_has_directional_column(self: [pylimer_tools_cpp.DumpFileReader](#pylimer_tools_cpp.DumpFileReader), header_key: [str](https://docs.python.org/3/builtins/stdtypes.html#str), dir_prefix: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '', dir_suffix: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '') → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the header of the first section has all the three columns {dir_prefix}{x|y|z}{dir_suffix}.

* **Parameters:**
  * **header_key** – Name of the header section to check
  * **dir_prefix** – Prefix for the directional columns (default: “”)
  * **dir_suffix** – Suffix for the directional columns (default: “”)
* **Returns:**
  True if all three directional columns (x, y, z) exist

#### read(self: [pylimer_tools_cpp.DumpFileReader](#pylimer_tools_cpp.DumpFileReader)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Read the whole file.
