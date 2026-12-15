<a id="sphx-glr-auto-examples-readers-writers"></a>

# File I/O: Readers & Writers

`pylimer-tools` provides comprehensive support for reading and writing LAMMPS and simulator file formats, enabling seamless integration with molecular dynamics workflows.

The library supports four main file I/O workflows:

1. **Reading LAMMPS data & trajectory files** — Complete system configurations and streaming dump snapshots
2. **Writing & converting LAMMPS data files** — Custom atom styles, extracted frames, and bond-swapping molecule indices
3. **Reading LAMMPS & simulator output files** — Thermodynamic logs, time/correlation/histogram averages, and DPD outputs
4. **Caching & unit conversions** — Automatic reader caching and LAMMPS-to-SI unit conversions

## Examples in This Section

**Structure & Trajectory Readers**

- **Data File Reader** (`plot_data_file_reader.py`): Load single or sequential LAMMPS data files via [`UniverseSequence`](../../api/pylimer_tools_cpp.UniverseSequence.html.md#pylimer_tools_cpp.UniverseSequence) and inspect atom/bond counts.
- **Dump File Reader** (`plot_dump_file_reader.py`): Read LAMMPS trajectory dump files with [`UniverseSequence`](../../api/pylimer_tools_cpp.UniverseSequence.html.md#pylimer_tools_cpp.UniverseSequence) and [`DumpFileReader`](../../api/pylimer_tools_cpp.DumpFileReader.html.md#pylimer_tools_cpp.DumpFileReader).
- **Streaming Dump File Reader** (`plot_memory_efficient_dump_file_reading.py`): Process large trajectories frame-by-frame with `forget_at_index` to maintain a flat RSS memory footprint.

**Data File Writers & Converters**

- **Data File Writer** (`plot_data_file_writer.py`): Export universes with [`DataFileWriter`](../../api/pylimer_tools_cpp.DataFileWriter.html.md#pylimer_tools_cpp.DataFileWriter), including custom `AtomStyle.FULL` formats and bond-swap molecule indexing.
- **Extract Trajectory Frame** (`plot_convert_trajectory_to_frame.py`): Extract a snapshot from a LAMMPS dump trajectory and save it as a standalone data file.
- **Convert for Bond Swapping** (`plot_convert_for_bond_swapping.py`): Re-index molecule IDs by distance from crosslinkers for constant-strand-length LAMMPS `fix bond/swap`.

**Log, Averaged & Simulator Output Readers**

- **Log & Thermo File Reader** (`plot_log_thermo_file_reader.py`): Parse multi-section LAMMPS `thermo` logs with `read_log_file`.
- **Time-Averaged Data Reader** (`plot_time_averaged_data_reader.py`): Read scalar and sectioned vector outputs from `fix ave/time` via `read_averages_file`.
- **Correlated Averages Reader** (`plot_correlated_averages_reader.py`): Load autocorrelation outputs from `fix ave/correlate` and `fix ave/correlate/long`.
- **Histogram Reader** (`plot_histogram_reader.py`): Parse and plot histogram outputs from `fix ave/hist`.
- **pylimer-tools Output Reader** (`plot_pylimer_tools_output_reader.py`): Read averaged simulation outputs produced by `pylimer-tools` simulators via `read_avg_file`.

**Caching & Units**

- **Performance and Caching** (`plot_performance_caching.py`): Compare uncached vs. cached thermo parsing with `extract_thermo_params`.
- **Unit Conversion** (`plot_unit_conversion.py`): Convert between LAMMPS unit styles (`real`, `metal`, `si`, `nano`, `lj`) and SI units via `UnitStyleFactory`.

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->
