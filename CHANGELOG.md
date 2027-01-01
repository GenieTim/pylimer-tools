# Changelog

## main

### Breaking Changes
- `UniverseSequence`:
  - `compute_msd_for_atoms`, `compute_msd_for_atom_properties` and `compute_distance_autocorrelation_from_to` average over all time origins by default (`nr_of_origins=-1`) instead of 25, if there are at least 32 uniformly spaced frames and `reduce_memory=False`. This changes their results, and lowers the statistical error. Pass `nr_of_origins=25` for the previous behaviour.
  - Decreasing timesteps in a dump file raise an error in these methods, instead of silently using the frames after the last reset only. Pass `timestep_reset_policy=TimestepResetPolicy.USE_AFTER_LAST_RESET` for the previous behaviour.
  - `compute_vector_from_to_atoms` and `compute_distance_from_to_atoms` return NumPy arrays of shape `(n_frames, n_pairs, 3)` and `(n_frames, n_pairs)` instead of lists.
  - Both of them include the frames before a reset of the timestep, which were skipped before.
  - Dump files without atom ids raise a `RuntimeError`.
- `NormalModeAnalyzer.solve_approx()` without a configuration uses `HybridConfig()` for all sizes, instead of SLQ above 30000 nodes, which did not resolve the slowest modes. Above about 2.7 million nodes, it computes fewer low modes exactly, to limit the memory. Pass `SLQConfig()` for the previous behaviour.
- `MCUniverseGenerator`:
  - The same seed can give a different network, and different entanglements, than before.
  - The `add_*` methods reject negative counts and invalid chain lengths, and the `link_*` methods a `c_infinity` that is not finite and positive, with a `ValueError`.
  - C++: `MaxDistanceProvider::getMaxDistance` takes $C_\infty$ as second argument.
- `prepare_structure_generation`, `generate_structure` and `is_active_network` validate their arguments, and raise a `ValueError` for invalid ones, e.g., a `target_p` outside [0, 1]. They take keyword arguments only.
- Entanglement sampling for force balance (`MEHPNetwork`, `MEHPSimulator`):
  - `with_crosslinkers` is renamed to `ignore_crosslinks`, which is what it always did, and `filter_dangling_and_soluble` is replaced by `filtering_mode`, an `EntanglementFilteringMode`, as in `MCUniverseGenerator.get_mehp_simulator`.
  - `same_strand_cutoff` defaults to 3 everywhere, instead of 0 or 2 in some methods. This changes the sampled entanglements if it is not passed.
  - Positions of sampled entanglements, and the initial coordinates of links, lie inside the box instead of being centred on the origin.
- `MEHPNetwork.get_gamma_factors_in_dir` takes `(u, dir, b02=-1.0, is_2d=False)`, i.e., `dir` before `b02`.
- The array properties of `MEHPNetwork`, `StrandPairEntanglements` and `CrosslinkerUniverse` are read-only copies; assign a whole array to change them. `MEHPSimulator.network`, `MEHPSimulator.last_solve_result` and `MEHPNetwork.box` are copies, too. Previously, they could refer to freed memory after the network changed.
- The trailing options of the `MEHPNetwork`, `MEHPSimulator` and `DPDSimulator` constructors, the MEHP solver configurations, `DPDSimulator.config_bond_formation`, `randomly_sample_entanglements*`, `get_mehp_network` and `get_mehp_simulator` are keyword-only.
- `get_atom_types()`, `get_vertex_degrees()` and the per-atom, per-bond and per-angle getters of `DataFileReader` return NumPy arrays instead of lists. `get_edges()` returns the vertex IDs as unsigned 32-bit integers; convert them, e.g., with `.astype(np.int64)`, before subtracting or multiplying them.
- C++: `EntanglementFilteringMode` replaces the `bool` for filtering dangling and soluble strands.
- `DPDSimulator.assume_box_large_enough()` is removed; use the identical `config_assume_box_large_enough()`.
- `UnitStyleFactory.get_everares_et_al_data` is renamed to `get_everaers_et_al_data`.
- Binary archives written by earlier versions that contain sparse matrices cannot be loaded anymore.
- pandas 2.0 or newer is required, macOS 14 or newer, and a compiler with C++23 support to install from source.

### New Features
- `NetworkGenerationConfig` collects the settings of `pylimer_tools.generate_network`. Its functions accept it as `config`, or its fields as keyword arguments.
- `UniverseSequence` supports slices and negative indices, and `max_tau` for `compute_distance_autocorrelation_from_to`. `max_tau` is in timesteps, or in frames for a sequence of data files.
- The computations of `UniverseSequence` release the GIL, and one sequence can be used from several threads.
- Universes read from dump files keep the angles and dihedral angles of the initial data file.
- `NormalModeSpectrum` accepts a `zero_tolerance`.
- `MaxDistanceProvider.get_max_distance()` accepts `c_infinity`.
- `MCUniverseGenerator` warns if the box is thinner than three times the root-mean-square end-to-end distance of the strands to link, since the minimum-image convention then compresses them.
- `read_data_file` and `read_dump_file` accept a single `AtomStyle`.
- More methods of `Universe`, the topology functions and the MEHP evaluators, as well as reading and writing files, release the GIL. The module declares support for free-threaded Python; using one object from several threads while modifying it still needs a lock.

### Bug Fixes
- Fix the units of the `ParameterType.KG_LJ` parameters: `.to(params.get("distance_units"))` returned lengths in nm instead of $\sigma$, and `get_entanglement_density()` returned the density per nm³ instead of per $\sigma^3$ (4.3 times too high for PDMS). This affected the networks and moduli of `pylimer-generate-network` and `pylimer-analyse-networks` with `KG_LJ`; the `GAUSSIAN` and `KUHN` parameters are unchanged. `distance_units` is now 1 `lj_sigma`, a unit of its own, instead of a quantity in nm. `Parameters` raises a `ValueError` for `distance_units` with a magnitude other than 1.
- `UniverseSequence`: the mean square displacement, distance vectors and autocorrelations of wrapped dump files without image flags ignored that atoms cross the periodic boundaries. They are unwrapped along the trajectory now, assuming that no atom moves by more than half the box between two frames.
- `MCUniverseGenerator`:
  - The `c_infinity` of the `link_*` methods was not considered in the maximum distance of `use_zscore_max_distance()`, which truncated the strands for $C_\infty > 1$.
  - `sample_entanglements` with an explicit `seed` sampled the entanglements for other strand conformations than those of `get_universe()`. Adding them to that universe, e.g., as bonds, connected beads far apart, which overestimated its modulus more than two-fold in the example on the limitations of KPM. The moduli from `get_mehp_simulator()` only change within the statistical uncertainty.
  - Partners very far away compared to the length of the strand had a weight of zero, i.e., could not be linked.
  - `link_strands_to_conversion` could stop before the target conversion with more strand ends than crosslink sites, if some ends found no partner, e.g., with loops disabled.
  - `link_strands_to_soluble_fraction` could miss its target if there are more strand ends than crosslink sites.
  - `remove_soluble_fraction` removed the free strands also if it failed.
- `NormalModeAnalyzer` handles matrices with negative eigenvalues, and recognises zero modes relative to the largest eigenvalue, i.e., for any magnitude of the spring weights.
- `pylimer-generate-network`, `pylimer-analyse-networks`, `pylimer-basic-lammps-stats` and `pylimer-displace-randomly` report invalid input as an error message instead of a traceback.
- `pylimer-generate-network` generates Gaussian strands, as it states. `pylimer-displace-randomly` displaces by up to `max_displacement` instead of half of it.
- Force balance:
  - Custom `MEHPForceEvaluator`s in Python do not deadlock for networks with many springs anymore, and their exceptions do not terminate the process.
  - Entanglements on dangling strands were placed in the reversed order, if the crosslink is at the end of the strand.
  - Networks with very small spring constants or lengths, e.g., in SI units, do not collapse anymore, and the Metal solvers do not stop early for them.
  - The stress per link includes primary loops that span the periodic box.
  - Energy, residuals and stress after a slip-link relaxation consistently consider the limit of the spring partitions.
- `detect_loop_entanglements` depended on the position of the origin of the box: strands shared by two cycles were only recognised if both were unwrapped from the same periodic image, which gave spurious or duplicate entanglements.
- `find_loop_entanglements` handles loops that span the periodic box, and loops sharing atoms in different periodic images.
- `Atom.mean_position_with*` returns positions inside the box, also if the box is not centred on the origin.
- The iterators of `Molecule` and `UniverseSequence` can be continued after `next()`.
- Exceptions in parallel computations, e.g., if the memory does not suffice, are raised instead of terminating the process.
- `NormalModeAnalyzer.from_matrix` accepts matrices with a zero diagonal.
- Reading and writing files:
  - Valid `.gz` and `.zst` files are not reported as truncated anymore, and errors when writing, e.g., on a full disk, are raised.
  - `DataFileReader` accepts tabs and repeated spaces in header lines.
  - `DumpFileReader` detects the byte order of binary dumps reliably, and returns the same box for binary and text dumps of triclinic systems.
  - `split_csv` works on Windows, and raises an error if its temporary files cannot be written.
  - Time steps and atom IDs are read as 64-bit integers on Windows, too, also by `UniverseSequence`.
  - Reading a directory raises an error instead of giving an empty file.
  - The thermo data extraction does not drop rows with scientific notation in the first columns anymore. `read_avg_file` handles empty files, and drops rows with any non-finite value.
- The `nano` unit style uses the defaults of LAMMPS for `dt` and `skin`, which were those of `si`.
- `PolymerDataFrame.query` raises a `ValueError` for unknown columns and unsupported operators instead of returning nothing, and compares numbers numerically.
- Installation from source:
  - The package is built with scikit-build-core instead of setuptools. `CMAKE_ARGS`, `DEBUG`, `HIGH_PERFORMANCE`, `NO_SERIALIZATION` and `VCPKG_ROOT` work as before; use `CMAKE_BUILD_TYPE` to set the build type.
  - NLopt and cereal are downloaded into the build directory instead of `vendor/`.
  - `pip install .` does not build the C++ tests anymore. It did so for debug builds, and for all later builds in the same checkout. Use `CMAKE_ARGS=-DBUILD_TESTING=ON` to build them nevertheless.
  - Release builds do not link the unoptimised NLopt of an earlier debug build in the same checkout anymore, also if built with CMake directly.
  - `NO_SERIALIZATION` does not persist for later builds in the same checkout anymore.
  - `HIGH_PERFORMANCE=0` and `NO_SERIALIZATION=0` are not treated as enabled anymore, and `DEBUG=true` does not crash the build.
  - The source distribution does not contain leftovers of locally built dependencies anymore.
  - `HIGH_PERFORMANCE` tunes for the actual CPU on ARM, e.g., Apple Silicon, where Apple's compiler tuned for the M1 on all of them.
- `ctest` finds the C++ tests from the root of the build directory.

### Documentation
- New example on the role of the `same_strand_cutoff` for the sampled entanglements, and for $G_\mathrm{eq}$, $G'$ and $G''$.
- The example caches affected by the changes above are recomputed. The results agree with the previous ones within the statistical uncertainty, except for the modulus of networks with entanglements as permanent bonds in the example on the limitations of KPM, which was more than twice too high (see `sample_entanglements` above).

### Performance
- `UniverseSequence.compute_vector_from_to_atoms` is about 19 times faster for a trajectory of 74000 frames of 32 atoms (35 ms instead of 660 ms).
- `ComputeBackend.AUTO` uses Metal for the approximate methods of `NormalModeAnalyzer` (`KPMConfig`, `SLQConfig`, `HybridConfig`) from 10000 instead of 3000 nodes with 12 or more CPU threads, where it was up to 4 times slower than the CPU. With fewer threads, where Metal pays off earlier, the limit decreases to 3000 nodes. As Metal computes in single precision, results for networks in between change slightly.
- `SLQConfig` and `HybridConfig` solve the tridiagonal eigenproblems of the Lanczos runs in parallel with Metal, too, and without computing full eigenvectors: SLQ of 4000 nodes takes 14 ms instead of 71 ms with Metal, and 11 ms instead of 16 ms on the CPU (M3 Pro).
- Small networks and `ComputeBackend.CPU` do not compile the Metal shaders anymore, which took about 45 ms in the first call.
- `MCUniverseGenerator.relax_crosslinks` uses the linear force balance solver, about 3 times faster for 5000 and 50000 crosslinks, and falls back to the nonlinear one if it does not converge.
- The density of states of `NormalModeAnalyzer` is evaluated about 5 times faster (0.7 ms instead of 3.7 ms for 2000 points and 2048 moments).

## v0.10.0

This release adds a Metal GPU backend and many options from the literature to the `DPDSimulator`, reads and writes compressed files, speeds up most analyses, and fixes many bugs in the simulators, readers and statistics. Many entries below change results, also for the same seed; read the breaking changes before upgrading.

### Breaking Changes
- Structural statistics:
  - `compute_dxs`, `compute_dys`, `compute_dzs` take `(atom_ids_from, atom_ids_to)`, and bulk results are NumPy arrays instead of lists.
  - `compute_radius_of_gyration*` are renamed to `compute_squared_radius_of_gyration*`, which is what they always returned.
  - The end-to-end functions share the defaults `crosslinker_type=2, derive_image_flags=True`. Pass `derive_image_flags=False` for coarse-grained universes with bonds longer than half the box.
  - Strands of zero length count in the end-to-end statistics; `nr_of_excluded_zero_length` is now `nr_of_zero_length`.
- `Correlator`: `evaluate(subtract_squared_mean)` returns `(times, correlation)`; `npcorr`, `raw_t`, `raw_f`, `level` and `norm` are removed; `p` must be divisible by `m`.
- `MCUniverseGenerator`: the same seed can give a different network than before, e.g. with strand-to-strand linking or star cross-linkers. `white_noise` is replaced by the `PositionDistribution` enum, and `get_current_nr_of_atoms`/`get_current_nr_of_bonds` are removed. Linking strands to strands respects the maximum distance strictly, and warns if the target conversion is out of reach.
- `MCUniverseGenerator.relax_crosslinks()` relaxes with tracked periodic offsets by default; pass `assume_box_large_enough=True` for the previous minimum-image behaviour. The `in_sqrt_multiplier` of `use_zscore_max_distance()` defaults to the mean squared bead distance of the generator (previously `1.0`).
- `NormalModeAnalyzer`: the constructor takes `(spring_from, spring_to, weights, num_nodes)`; `num_soluble_clusters` is renamed to `num_connected_components`; `ComputeBackend.CUDA` is removed. Backends, solvers and mode counts that cannot be honoured raise an error instead of silently falling back.
- A `Correlator` serialized by an earlier version cannot be loaded anymore (its matrices are stored row-major now).
- An `MCUniverseGenerator` serialized by an earlier version cannot be loaded anymore (it stores the chain equilibration mode now).
- `count_atoms_in_skin_distance` raises a `ValueError` for bin edges that are not finite.
- `StrandCategory` is an `enum.Enum` instead of an `enum.IntEnum`, i.e., its members no longer compare equal to integers.
- `DPDSimulator` (results change for the same seed):
  - With `with_MC=True`, the MC sequences run when the *global* step is a multiple of `config_num_steps_dpd`, instead of at the start of every `run_simulation` call. Chunked runs now keep the configured DPD:MC ratio.
  - The slip-spring MC moves use the thermostat temperature $\sigma^2 / (2\gamma)$ instead of the instantaneous kinetic temperature.
  - Slip-springs no longer shift onto beads of the crosslinker type.
  - Bond formation is attempted when the *global* step is a multiple of `attempt_bond_formation_every`, instead of counting from the start of every `run_simulation` call.
  - Pair forces on the CPU are evaluated in cell order, so the same seed assigns the random numbers to other pairs than before.
  - The caches of the curing, shear deformation and slip-spring rheology examples are recomputed accordingly. The averages of the latter two agree with the previous ones within the statistical uncertainty. Those of the curing example do not: it uses 2700 instead of 100 crosslinkers now, since the strands of `MCUniverseGenerator` were truncated in the small box, which lowered their moduli.
- `DataFileWriter` compresses its output if the file name ends in `.gz`, `.gzip`, `.zst` or `.zstd`; pass `CompressionFormat.NONE` to `config_compression()` for the previous behaviour.
- `DPDSimulator`:
  - Slip-spring relocation uses the Metropolis–Hastings criterion by default; `config_slip_spring_relocation_acceptance(SlipSpringRelocationAcceptance.METROPOLIS)` selects the published rule, which violates detailed balance.
  - Timings are only printed after `config_print_timings()`.
  - Restart files of earlier versions cannot be read anymore.
  - `config_allow_relocation_in_network(True)` also applies next to beads with more than two bonds, instead of next to beads of the crosslinker type only. It had no effect on networks from `config_bond_formation` without such beads.
  - Invalid values for lambda, the spring constant, the restart output and the MSD atom lists are rejected.
  - C++: `addBond(s)` is renamed to `addEdge(s)` since it takes vertex indices, `resetBondDuplicationPenalty` to `resetSlipSpringActivity`.
- The header of average output files starts with `OutputStep` instead of `# OutputStep`. `read_avg_file`, `read_averages_file` and `AveFileReader` read both.
- `pylimer_tools.calc.mehp_utilities` is removed. Use `MEHPSimulator` or `pylimer_tools.calc.miller_macosko_theory` instead.
- `miller_macosko_theory` and `stoichiometric_relationships`:
  - `compute_strand_number_density` returns a number density (1/volume) instead of a molar concentration, and uses the number-average molecular weight. The previous value was too high for strands of different molecular weights.
  - `compute_modulus_decomposition` and `predict_shear_modulus` require `g_e_1` (previously silently that of PDMS) and take all arguments but `network` by keyword. `nu` must be a number density. All moduli are in MPa. The ideal ANM and PNM moduli exclude monofunctional strands.
  - `predict_number_density_of_junction_points` and `predict_number_density_of_network_strands` use the crosslinkers per volume of the network if `crosslinker_number_density` is omitted, instead of their weight fraction; `r` and `p` precede `b2` in the former.
  - `predict_gelation_point` returns `math.inf` if gelation is unreachable, `predict_maximum_p` returns 1.0 instead of `None` for `r = 0`, and `compute_entanglement_modulus` has no `temperature` argument anymore.
  - Invalid arguments raise a `ValueError` instead of an `AssertionError`.
  - `predict_gelation_point` rejects `b2` outside [0, 1].
  - The entanglement modulus with monofunctional strands or solvent (all functions that compute it) is lower than before, since entanglements with these are never trapped: $T_e = w_{B_2}^2 (1 - \beta)^4$. The weight fraction $w_{B_2}$ of the bifunctional strands is inferred from the network, or from `b2` for strands of equal molar mass. Pass `w_bifunctional` to set it, or `w_bifunctional=1.0` for the previous behaviour. `compute_trapping_factor` cannot infer it, i.e., needs `w_bifunctional`.
- `Universe.compute_end_to_end_vectors_by_key()` and the end-to-end functions of `structure_analysis` follow the strands bead by bead instead of using the minimum image, and include primary loops. Parallel strands without beads get the key suffixes `#2`, `#3`, etc. Mean vectors are NumPy arrays.
- `pylimer-analyse-networks` prints the crosslinker conversion $p_A$ and the extent of reaction $\max(p_A, p_B)$ with labels.
- `optimize`, `optimize_floats`, `optimize_ints` and `optimize_objects` are merged into `reduce_mem_usage`, which returns a copy and preserves all values by default; see `allow_float32`, `allow_unsigned` and `inplace`.
- `is_current_cache` and the `old` argument of `get_cache_file_name` are removed. `get_tail` rejects fractions outside [0, 1], and `max_percentage` limits `percentage`, too.
- `Molecule.get_edges()` and `Molecule.get_bonds()` return NumPy arrays instead of lists.
- `MEHPSimulator(universe)` replaces bifunctional crosslinkers by chain beads by default (since v0.8.0, not mentioned there), unlike `MEHPForceRelaxation` and `MEHPForceBalance` before. This changes the number of (active) strands and nodes, and `get_gamma_factor()`, which averages over the strands, but not the modulus. Pass `keep_2functional_crosslinkers=True` for the previous behaviour, which `MCUniverseGenerator.get_mehp_simulator()` still has.
- `MEHPSolver.solve`, `MEHPNetwork.simplify` and `MEHPNetwork.deform_to` raise if `u` is not a writeable, one-dimensional float64 array, instead of silently not updating it.
- C++ errors are no longer also printed to stderr.
- `RouseBrownianSimulator`:
  - The linear solver is chosen automatically by default (`RouseSolverType.AUTO`) instead of always being `DIRECT_LDLT`.
  - A `Universe` whose image flags are all zero is unwrapped along its bonds. Pass `unwrap_mode=RouseUnwrapMode.IMAGE_FLAGS` for the previous behaviour, and `RouseUnwrapMode.BOND_CONTOUR` for universes whose non-zero flags do not match their bonds.
- C++: `AMGConfig::maxCoarseningRatio` is removed, `preSmoothingSteps`/`postSmoothingSteps` are replaced by `smoothingSteps`. `gradientDescent*` moved from `Eigen` to `pylimer_tools::utils`.
- Python 3.10 or newer, and CMake 3.30 or newer to build from source, are required. The `test` extra is removed.
- `read_averages_file` splits at any whitespace by default (`sep=r"\s+"`) instead of at single spaces, which shifted the columns of aligned files.
- C++: `segmentwise_norm_max`, `all_components_finite` and `split(string, char)` are removed. `removeRows` requires indices flagged as sorted and unique to be so. `MEHPNetwork::removeSpringsAndCollectMatrixUpdates` does not update a right-hand side anymore.

### New Features
- `DataFileReader`, `DumpFileReader` and `UniverseSequence` read gzip- and zstd-compressed files (text and binary dumps). `DataFileWriter` writes them, see `config_compression()` and `config_compression_level()`. The wheels for Linux, macOS and Windows support both, the WebAssembly wheel neither; when building from source, it depends on zlib and libzstd being available (#15).
- `DPDSimulator.config_verlet_skin()` sets the skin of the new Verlet neighbour list on the CPU; by default, the skin is chosen from the time step (#9).
- `compute_bond_displacements()`, `compute_dihedral_angles()`, `get_dihedral_angles()`, `compute_end_to_end_vectors()` and `get_cluster_masses()`.
- `MCUniverseGenerator` can be constructed from a `Box`, and `config_max_distance_provider()` is available from Python; `pylimer-generate-network` accepts `--seed` and `--relax-crosslinks`.
- `NormalModeAnalyzer.from_universe(universe, entanglements=[(atom_id, atom_id), ...])`, and a `seed` for the KPM, SLQ and hybrid configurations.
- Metal GPU backend for `DPDSimulator` on Apple Silicon (single precision): select it with `config_backend(DPDBackend.METAL)`, or with `DPDBackend.AUTO` for systems of at least 1000 atoms. The default remains `DPDBackend.CPU`. `is_metal_available()` and `get_effective_backend()` tell what is used.
- `DPDSimulator` options needed to follow the procedures of the reference papers (see the new docs page "Reproducing Published DPD Procedures" and two new gallery examples):
  - `config_bond_rest_length()` for covalent bonds $U = \frac{k}{2}(|r| - r_0)^2$ (Nikunen et al., 2007), on CPU and Metal.
  - `config_pair_a()`, `get_pair_a()`, `clear_pair_a()` for per-type repulsions $a_{ij}$, e.g. for Flory–Huggins mixtures (Groot & Warren, 1997), on CPU and Metal.
  - `config_pair_virial_contribution(PairVirialContribution.CONSERVATIVE_ONLY)` for the conservative-force pressure of Groot & Warren (1997).
  - `config_slip_spring_collapse_handling(SlipSpringCollapseHandling.REJECT)` to discard shift moves that put both slip-spring ends on one bead (Schneider et al., 2021); the default keeps re-creating the slip-spring at random (Langeloth et al., 2013).
  - `config_bond_formation(..., allow_intramolecular=False)` forms bonds only between different original molecules (Schneider et al., 2021).
  - `config_slip_spring_ensemble(SlipSpringEnsemble.GRAND_CANONICAL)` lets the number of slip-springs fluctuate at a given fugacity, with Glauber hops, and creation and destruction at the chain ends (Masubuchi et al., 2016). See `config_slip_spring_fugacity()`, `config_slip_spring_hop_probability()` and `run_slip_spring_kinetics()`.
  - `config_integrator(DPDIntegrator.DPD_VV)` and `config_random_force_distribution(RandomForceDistribution.GAUSSIAN)` (Nikunen et al., 2007), on the CPU only.
  - `config_slip_spring_redundancy_handling(SlipSpringRedundancyHandling.FULL_FORCE)` lets slip-springs parallel to other bonds exert their force (Langeloth et al., 2013).
  - `config_slip_spring_crosslink_handling(SlipSpringCrosslinkHandling.EXCLUDE_CROSSLINKED_BEADS)` keeps slip-springs off both beads of each formed bond, and on their chains (Schneider et al., 2021).
- `Universe.displace_atoms()` displaces all atoms at once; `Universe.compute_end_to_end_vectors_by_key()` returns the strand end-to-end vectors by molecule key (used by `compute_end_to_end_vectors` and `pylimer-displace-randomly`).
- `BatchedCorrelator` correlates many synchronized signals at once, with the same results as one `Correlator` per signal (#14).
- `Universe.compute_dangling_chain_weight_fraction()` and `Universe.compute_lower_bound_soluble_weight_fraction()`, used by the corresponding functions in `structure_analysis` (#14).
- `MCUniverseGenerator.config_chain_equilibration_mode(ChainEquilibrationMode.EXACT_GAUSSIAN)` samples Gaussian chains exactly instead of equilibrating them with Metropolis steps. The functions `sample_strand_beads_on_demand`, `randomly_sample_entanglements` and `randomly_sample_entanglements_on_demand` offer it as `equilibration_mode` (#13).
- `DPDSimulator`: `set_num_omp_threads()`, `deform_box_immediately()`, `reseed_randomness()`, `config_verlet_skin_mode()`, `config_print_timings()` and pickle support. `run_simulation` releases the GIL.
- `pylimer_tools.calc.miller_macosko_generalizations`: mixtures of species of any functionality, $M_n$ and $M_w$ before the gel point, the composition of the sol, and strands with ends of unequal reactivity. A new docs page and a gallery example relate the functions to the equations of the original publications, and list their misprints.
- `b2` defaults to 1 in all functions of `miller_macosko_theory` if there is neither a network nor a monofunctional strand type.
- Miller–Macosko number densities for any crosslinker functionality, from `r` and `p` alone, and named tuples for results with several values.
- `Universe.get_functionalities_of_type()`, `determine_chain_functionality_per_type()`, `count_strands_by_functionality()`, `count_bonds_between_crosslinkers_and_strands()` and `compute_backbone_weight_fraction()`.
- `MEHPSolver.solve` and `MEHPNetwork.simplify` report displacements also if links are removed: those of the remaining links come first, the rest of `u` is NaN.
- `pylimer_tools.calc` exports its submodules, `pylimer_tools.utils` its functions. The nomenclature defines $r$, $p_A$, $p_\min$, $f$ and $b_2$.
- `RouseUnwrapMode`, `RouseSolverType.AUTO` and `RouseBrownianSimulator.get_effective_solver_type()`; `RouseSimulationResult` can be pickled.
- `DPDSimulator` and `RouseBrownianSimulator` runs can be interrupted with Ctrl+C.
- Long-running methods of `MEHPSimulator`, `MEHPSolver`, `NormalModeAnalyzer`, `ResistanceDistanceAnalysis`, `MCUniverseGenerator` and the entanglement detection release the GIL. Do not modify an object in one thread while a method of it runs in another. `MEHPSimulator` runs can be interrupted with Ctrl+C.
- The package is marked as typed (`py.typed`), and wheels are built for Python 3.13 and 3.14. There are separate wheels for Macs with Apple Silicon and with Intel processors, both with OpenMP and for macOS 13.3 or newer.

### Bug Fixes
- `NormalModeAnalyzer.solve_exact(num_modes=...)` skipped copies of degenerate eigenvalues, which are common in polymer networks, and returned higher ones instead. The number of eigenvalues found by shift-invert is verified now.
- `NormalModeAnalyzer.solve_exact` with `NormalModeSolver.SPARSE_SLICING`, which `AUTO` uses for components of more than 5000 nodes, could return zero modes as tiny positive eigenvalues, i.e., a spurious plateau in $G(t)$, and resolved degenerate eigenvalues to $10^{-6}$ only.
- `MCUniverseGenerator.get_mehp_simulator` and `get_mehp_network` placed entanglements in the periodic image closest to the straight line between the strand ends instead of the one the strand runs through. This overestimated the modulus of systems with a box length below about 2.5 times the end-to-end distance of the strands. `StrandPairEntanglements` has the new attributes `contour_vector_1` and `contour_vector_2` for this. Entanglements between free chains, i.e., sampled with `EntanglementFilteringMode.NONE`, now contribute to the modulus, too.
- `LinearSystemMEHPSolver` with `assume_box_large_enough=True` reported convergence for networks out of equilibrium if springs changed their periodic image. It now solves again until the images are consistent, which lowers the modulus further: by about 6% even for a box of three times the end-to-end distance of the strands. Prefer `assume_box_large_enough=False`.
- The example caches affected by the previous fixes (inactive removal, coarse-graining, representative volume, limitations of KPM, topology and viscoelasticity, cutoff and PBC artifacts) are recomputed, and the conclusions in the examples updated: small boxes underestimate the modulus instead of overestimating it, and the minimum-image convention is inaccurate for larger boxes than stated before.
- `compute_bond_vectors` ignored the periodic boundary conditions.
- `MCUniverseGenerator`: strand-to-strand linking could use negative weights, star arms were weighted by the functionality, and backtracking could undo the wrong step. Generated universes now contain wrapped coordinates with image flags.
- `NormalModeAnalyzer`: every Metal solve leaked its buffers, and the Metal shaders failed to compile on some systems, silently running on the CPU instead. KPM could use a too small spectral bound and smeared the zero modes into slow modes. Shortcuts for ideal topologies were also applied to pinned matrices.
- Block-average output (`config_average_output`) divided each window by the full `output_every / use_every` samples, so a window with fewer samples (e.g. the first one after configuring the averages in the middle of a run) was too small (e.g. $k_B T \approx 0.7$ instead of 1). Averages are now taken over the samples actually collected. Restart files written before this version restart their current averaging window.
- `DPDSimulator` with free single beads (e.g. solvent): slip-springs could attach to them, after which the next shift move raised "Only crosslinkers are allowed to be single beads". Free beads are now never slip-spring partners nor relocation targets.
- `DPDSimulator` restart files keep the order of the chain ends, so that a restarted run matches an uninterrupted one.
- `link_strands_to_soluble_fraction` could stop above the target soluble fraction after undoing links. The result is now at or below the target, unless there are no more strand ends to link.
- `DPDSimulator`:
  - Runs started with outdated forces after changing parameters or bonds.
  - An exception during a Metal run left an outdated state on the CPU, Metal bond forces lost precision for chains many box images away, and the Metal cell grid was limited to 2e6 cells.
  - `config_bond_formation(0, {})` raised an error instead of stopping the bond formation.
  - Shifting slip-springs one end at a time could raise an error after dynamic crosslinking, and violated detailed balance with `config_shift_possibility_empty(False)`.
- `read_avg_file` returned no data for files with a single averaged value.
- File readers could return cached data of another file with the same relative path, or outdated data. The cache is now private to the user, written atomically, and ignored if corrupted.
- Miller–Macosko probabilities below the gel point, at complete reaction and for $f = 2$ no longer warn or raise, weight fractions of a network without bonds respect an explicit conversion, and quantities of different unit registries can be combined.
- `unify_data_stepsizes` dropped rows for decimal step sizes.
- `measure_weight_fraction_of_backbone` subtracted dangling chains of soluble clusters twice, and `compute_dangling_chain_weight_fraction` counted a crosslinker once per dangling chain.
- End-to-end functions with `derive_image_flags=False` raised an error for rings without crosslinkers.
- Metal force balance: concurrent solves shared GPU buffers, failed GPU commands went unnoticed, primary loops spanning the periodic box were ignored, and convergence was misreported after the CPU fallback. A solve that misses `residual_reduction` now raises or returns `ExitReason.MAX_STEPS`, also if it stopped early.
- Arrays passed to Python `MEHPForceEvaluator` overrides could refer to freed memory after the call.
- The runtime dependencies are declared, and the source distribution contains the Metal sources needed on macOS.
- Serialization to files uses binary mode (relevant on Windows), and reports files that cannot be opened as well as invalid content.
- Inconsistent indices when removing links or strands raise an error instead of corrupting memory in release builds.
- `RouseBrownianSimulator` started with bonds as long as the box for chains that cross the periodic boundary without image flags, and a failed conjugate gradient step left partially updated positions.
- Gradient descent solvers reported a non-finite residual as converged.
- The direct solvers of `LinearSystemMEHPSolver` (`SLESolver.SIMPLICIAL_LLT`, `SIMPLICIAL_LDLT`, `SPARSE_LU`, `ACCELERATE_LLT`) failed on most networks, since the linear system is singular. They now fix one link per connected component. Direct solvers also yield the same link positions as `CONJUGATE_GRADIENT`, instead of shifting whole components.
- `detect_loop_entanglements` with `LoopCycleMode.MINIMAL_PER_STRAND` counted cycles of several strands once per strand. The number of cycles, linked pairs and intersections can be lower than before. The cache of the PDMS loop entanglement example is recomputed accordingly: the mode finds at most 20 % more cycles than `MINIMUM_CYCLE_BASIS` there, instead of 4 to 6 times as many.
- Pickling a `Universe` raised a `UnicodeDecodeError`.
- `read_multi_section_separated_value_file` failed for integer columns that are missing in some sections or continue with decimals, and did not recognise exponents with a plus sign as numbers.
- `MCUniverseGenerator` miscounted the atoms of systems with more than 2^31 beads.
- Installing with `pip` built with `RelWithDebInfo` instead of `Release`.

### Performance
- Normal mode analysis with `HybridConfig` solves small components densely without full-length vectors: 600 chains of 50 beads take 0.15 s and 19 MB instead of about 4 s and more than 8 GB.
- Strand-to-strand linking with a maximum distance scales nearly linearly with the number of strands (5e4 strands: 1.0 s instead of 15.6 s). Bond lengths, bonds, dihedral detection and soluble fractions are 3 to 14 times faster for 1e6 atoms.
- OpenMP parallelization of bounded cycle search, loop entanglement detection, Monte Carlo network generation, bond-length and end-to-end statistics, end-to-end vectors, MSD and distance autocorrelation, bond and angle computations, `Box` batch operations and several `MEHPNetwork` loops. Results do not depend on the number of threads.
- `ResistanceDistanceAnalysis` peels dangling trees and contracts chains of bifunctional beads, and obtains the total resistance per node, Kirchhoff index and resistance centrality by selected inversion instead of one linear solve per bead (#11).
- Loop search (`find_loops`, `count_loop_lengths`) runs on the network with contracted chains and computes biconnected components only once. The order of the returned loops can differ from before (#12).
- Time-averaged MSD and end-to-end autocorrelation of `RouseBrownianSimulator` use FFTs, i.e., scale as $O(M \log M)$ instead of $O(M^2)$ with the number of frames $M$ (#12).
- Faster `Correlator` (vectorizable, row-major), and resistance-distance factorization via Accelerate's sparse LDL^T on macOS (`SparseLDLTSolver`; Eigen's BLAS is routed to Accelerate there as well).
- Blue-noise placement of cross-linkers searches the nearest sample on a periodic grid instead of comparing with all previous samples (#13).
- `link_strands_to_soluble_fraction` narrows down the number of links with a topological estimate, so that only few force relaxations are needed. The last one still decides, but the same seed can give a different network than before (#13).
- `count_atoms_in_skin_distance` visits every pair once and looks up its bin directly; the counts are unchanged. Autocorrelations of `AveFileReader` use an FFT if many lags are requested (#14).
- `DPDSimulator` bond forces on the CPU are multithreaded, about 3.5 times faster and need about a third of the memory (1e6 beads). Runs are reproducible for a fixed number of threads.
- Stoichiometric imbalance, extent of reaction and strand counts are about 3 times faster, and the statistics of `pylimer-analyse-networks` about 8 times (1e6 atoms).
- `RouseBrownianSimulator` steps are 2 to 4 times faster with conjugate gradient, and about 2 times with LDLT on large networks on macOS. The AMG solver holds about 40 % less memory.
- `SLESolver.CONJUGATE_GRADIENT_INCOMPLETE_CHOLESKY` needs about 7 times fewer iterations (1e5 strands: 0.43 s instead of 2.8 s), as the preconditioner is computed from a positive matrix.
- The spectral Kirchhoff index is 4 to 8 times faster, dump files without a number of atoms are read about 2 times faster, atom properties of a `Universe` are 3 to 20 times faster to access, and the Anderson acceleration of `SlipLinkRelaxationSolver` has less overhead.

## v0.9.0

This release replaces the `igraph` dependency with a custom `UniverseState` / `BondGraph` architecture, fixes several bugs that changed generated structures and weight fractions, and makes the solvers fail loudly instead of returning unconverged results. Many entries below change results, also for the same seed; read the breaking changes before upgrading.

### Breaking Changes
- **Platforms**:
  - macOS 13.3 or newer is required (first release whose libc++ ships floating-point `std::to_chars`).
  - Builds for x86-64 on Linux (including the wheels) target x86-64-v2, i.e., need a CPU from about 2009 or later. Set `CXXFLAGS="-march=x86-64"` when installing from source to support older ones.
- **API**:
  - `config_assume_network_is_complete()` now enables the setting when called without an argument (`assume` defaults to `True`, previously `False`), like `config_assume_box_large_enough()`. The setting itself is still `False` until configured.
  - `NLoptAlgorithm` is renamed to `NonlinearSolverAlgorithm` and gains `NEWTON_CG`, the new default of `MEHPNonlinearSolverConfig.algorithm` (previously `LD_MMA`). `MEHPNonlinearSolverConfig.method` and `NonlinearSolverMethod` are removed. `MEHPSimulator.run()` without a configuration, and the fallback of `pylimer-generate-network`, use `NEWTON_CG` as well.
  - The default `residual_reduction` of `MEHPLinearSolverConfig` is `1e-9` (previously `1e-6`): solver noise decided which strands counted as inactive, yielding too many active strands.
  - With `EntanglementMode.NONE`, free chains are no longer part of `MEHPNetwork`, as they carry no stress (with the other modes they are kept, since slip-links may be added to them). Their atoms still count towards weight fractions, but strand, spring and link counts are lower and the default `get_gamma_factor` average is over fewer strands. `include_free_chains` now defaults to `False`.
  - C++ only: `Box::minImageDistances` is removed, use `Box::handlePBC`. `AtomGraphParent` and `GraphUtils` are replaced by `UniverseState` and `BondGraph`.
- **Errors instead of silent failures**:
  - `LinearSystemMEHPSolver` and `SlipLinkRelaxationSolver` raise a `RuntimeError` if they stop before converging. `NonlinearOptimizationSolver` raises one if the result is not in mechanical equilibrium, whatever made the optimizer stop (step limit included; `max_relative_residual` sets the criterion). Set `non_convergence_behaviour = NonConvergenceBehaviour.RETURN` in the solver configuration for the previous behaviour. Before, e.g. `LD_MMA` could stop far from equilibrium and give wrong soluble fractions.
  - Entanglement sampling raises a `RuntimeError` if fewer than the requested minimum (`min_nr_of_entanglements` and its variants) can be placed.
  - On-demand entanglement sampling continues until the requested number of entanglements is reached or no pairs are left. Before, it could stop earlier if the minimum was met.
- **Random numbers** (the same seed yields different results):
  - `MCUniverseGenerator` draws partners in a different way; the distribution is unchanged.
  - Strand conformations and on-demand entanglement sampling use a different random number generator.

### Correctness Fixes (change results)
- **Generated structures**:
  - Random walks drew the polar angle instead of its cosine uniformly, so bonds were stretched along z (z had half of $\langle b^2 \rangle$, x and y a quarter each). Direction-dependent results of generated networks (e.g. entangled $G$ per direction) were affected.
  - The first bond of a chain between two cross-linkers consisted of two steps.
  - `MCUniverseGenerator` did not pick cross-linker sites uniformly, producing too many fully (and too few partially) reacted cross-linkers, and could skip the last link at full conversion.
- **Weight fractions**:
  - With `config_assume_network_is_complete(True)`, molecules held only by entanglements (entanglement links, entanglement springs or slip-links) counted as part of the network, such that the soluble weight fraction was too low and the dangling weight fraction too high. They now count as soluble, as with the default setting.
  - Atoms of removed primary loops (`remove_primary_loops`) dropped out of the total with `config_assume_network_is_complete(True)`, raising the soluble weight fraction. They now remain dangling (or soluble) material of their cross-linker.
  - Breaking too long strands (`spring_breaking_length`, `break_too_long_strands`) did not update the chemical clusters: parts of the network falling apart were not counted as soluble. With `config_assume_network_is_complete(True)`, the atoms of broken strands dropped out of the total instead. Half of a broken strand now stays attached to either of its ends.
  - Fix wrong soluble, dangling and active weight fractions after simplifying a network from `MCUniverseGenerator.get_mehp_simulator` or `get_mehp_network`. The atom count was inferred from the remaining strands instead of the generated system, giving e.g. $W_{dang} = 0$ after `INACTIVE_THEN_X2F`. These networks now report the same weight fractions as `MEHPSimulator(generator.get_universe())`, without needing `config_assume_network_is_complete(False)`. With `EntanglementMode.SPRING`, results may also differ before simplification: chains held only by entanglements now count as soluble.
- **Sliding slip-links**:
  - The three `SlipLinkRelaxationMethod`s converged to different, too high energies. Contour length was only exchanged between adjacent springs, which got stuck at any spring of minimum length; it is now distributed over all springs of a strand at once. Energies of affected networks are lower than before (about 0.3% in a test with 9e3 links).
  - `ALTERNATING_AMG` no longer stalls above the requested residual for small `xtol`.
  - `SlipLinkRelaxationSolver` counts a force residual at round-off level (1e-12 of the spring tensions) as converged, such that rerunning an equilibrated network does not fail.
- **I/O**:
  - Fix missing rows when parsing or writing large files with an OpenMP team smaller than requested (e.g. `OMP_THREAD_LIMIT`).
  - Keep the original exception type for errors raised in parallel `DataFileWriter` and `UniverseSequence` loops.
- **Entities**:
  - Fix `Molecule::getOverallBondSumFromTo` sign handling on closed primary loops (`vertexIdFrom == vertexIdTo`), `Molecule::getNrOfBondsFromTo` handling of 1-atom molecules, 64-bit `Universe::hashDihedralAngleType` / `DihedralList::type` shifting without 32-bit truncation, and pruning of stale angles/dihedrals in `Universe::removeAtoms`.

### Performance
- **`MCUniverseGenerator`**:
  - With a maximum distance configured (e.g. `use_zscore_max_distance`), the partner search samples a neighbour list cell first and accepts or rejects a site in it, instead of evaluating every crosslink in range, on a finer neighbour grid. Linking 1e5 strands of equal length took under 0.2 s instead of 2 s (N=100) or 6 s (N=1000). The gain is smaller for mixed strand lengths, and nearly gone if a few strands are much longer than all others.
  - Removing the soluble fraction takes linear instead of quadratic time.
- **Solvers**:
  - Jacobi-CG solves x, y and z with one shared matrix product, on up to four threads: about twice as fast on networks of 7e4 to 1e5 links, with no clear difference at 1e4 links. `CONJUGATE_GRADIENT` solves the spatial dimensions in parallel.
  - With sliding slip-links, `SlipLinkRelaxationSolver` (`ALTERNATING_AMG`) solves each linear system only to a thousandth of the current force residual instead of to full precision, and `MEHPNetwork::equilibrateSpringPartitions` evaluates the spring vectors once per equilibration instead of in every sweep. At ~1e5 links the run was about twice as fast, and the energy differed by less than $10^{-5}$ (relative).
  - Without Accelerate (or if it fails), sparse shift-invert eigenvalue computations of the normal mode analysis factorize with `Eigen::SimplicialLDLT` instead of `SparseLU`, which is faster on polymer-network Laplacians. Each factorization is verified, falling back to `SparseLU` if it is inaccurate.
  - The default `chunk_size` of `ResistanceDistanceAnalysis` is 8 (previously 128), which is faster.
- **Geometry and topology**:
  - `Box::handlePBC` is faster for arrays of distances in orthogonal boxes, and `Box::getOffset` does not allocate for a single `Eigen::Vector3d`.
  - `Molecule::getVerticesLinedUp` unordered traversal is $O(L)$ instead of $O(L^2)$ via local CSR adjacency, and `detectAngles` neighbour deduplication is $O(d)$.

### Other Changes
- `SLESolver.DEFAULT` and `SLESolver.AUTO` use `AMG_PCG` for networks with at least `auto_amg_min_nr_of_links` (new, default 300,000) links, and `CONJUGATE_GRADIENT` below that. Link positions agree with those of `CONJUGATE_GRADIENT` within the solver tolerance. `AMG_PCG` no longer moves the centre of floating clusters (or links without springs) to the origin, but places them like `CONJUGATE_GRADIENT` does.
- NLopt algorithms are restarted if they stop before reaching equilibrium.
- Floating-point numbers are parsed with [`fast_float`](https://github.com/fastfloat/fast_float) (new build dependency, fetched by CMake) on all platforms; `long double` tokens are parsed at `double` precision. They are formatted with `std::to_chars` unconditionally.
- The Metal kernels of the normal mode analysis are templates over the batch size (internal refactoring).

### Internal Architecture: `igraph` Removal & Modularization
- Removed the `igraph` dependency from C++/Python builds, `vendor/`, `requirements.txt`, documentation, and CI workflows.
- Replaced `AtomGraphParent` and `GraphUtils` with `UniverseState` (`AtomTable` with contiguous 1-based ID fast path and fallback index, lazy CSR `BondGraph` preserving self-loops, and copy-on-write state sharing), `EntityTypes.h`, and `UniverseSerialization.h`.
- Extracted `Universe` analysis and topology algorithms into `calc/InternalCoordinates`, `calc/UniverseStats`, `topo/ActiveNetwork`, `topo/CycleFinder`, `topo/Decomposition`, and `topo/LoopAnalysis`, and split `pybind11/entities.cpp` into `entities_{atom,box,molecule,universe,universe_sequence}.cpp` with full C++ and Python API parity.
- Moved `Box` implementations from `Box.h` into `Box.cpp` and added `CMakePresets.json` and `bin/build-fast.sh`.
- Added C++ test suites (`test_universe_storage.cpp`, `test_decomposition.cpp`, `test_loop_analysis.cpp`, `test_active_network.cpp`, `test_universe_stats.cpp`, `test_entities_benchmark.cpp`) and removed `test_graph_utils.cpp`.

## v0.8.0

### Loop Entanglement Detection, Cluster/Molecule Decomposition Optimizations & Test Modularization
- **Topological Loop Entanglement Detection (`EntanglementDetector`, `Universe`)**:
  - Add network-wide topological loop-catenation entanglement detection (`detectLoopEntanglements` / `detect_loop_entanglements`, `LoopCycleMode`, `LoopEntanglementResult`) extracting contractible polymer cycles, computing signed Gauss linking numbers under PBC, and deduplicating multi-cycle strand-pair hooks.
  - Add pairwise signed loop-loop intersection detection (`Universe::findLoopEntanglements` / `find_loop_entanglements`, `LoopIntersectionInfo`) under PBC.
- **Cluster & Molecule Decomposition Optimizations (`Universe`, `Molecule`)**:
  - Optimize cluster and molecule decomposition in `Universe` and `Molecule`, and add `Universe::getNrOfClusters` (`get_nr_of_clusters`), `Universe::getClusterSizes` (`get_cluster_sizes`), `Universe::getNrOfMolecules` (`get_nr_of_molecules`), and multi-type `Universe::getMolecules(const std::vector<int>&)` (`get_molecules(atom_types_to_omit=...)`).
- **Examples & Test Modularization**:
  - Add PDMS loop entanglement detection example (`examples/structure_analysis/plot_loop_entanglement_detection_pdms.py`, `examples/structure_analysis/_loop_entanglement_pdms_runner.py`, and precomputed cache `examples/structure_analysis/data/loop_entanglement_pdms_cache.npz`).
  - Refactor C++ Catch2 tests using shared helpers (`tests/pylimer_tools_cpp/catch_helpers.h`) and separate benchmark targets (`test_force_balance_benchmark.cpp`, `test_normal_mode_analysis_benchmark.cpp`, `test_readers_writers_benchmark.cpp`, `test_vector_utils_benchmark.cpp`).

### General 3D Triclinic Boxes, Exact Voronoi Minimum-Image PBC, Descriptor-Driven `DataFileWriter` & Simulator Refinements
- **Breaking Changes**:
  - **`Box`, `ShearPlane`, `Axis` & Triclinic / General Cell Mechanics**:
    - Replaced `Box`'s axis-length + scalar simple-shear state with an origin vector `loCoords` and a general right-handed $3 \times 3$ cell matrix $H = [a, b, c]$ (`cellMatrix`), supporting orthorhombic, LAMMPS upper-triangular triclinic (`xy`, `xz`, `yz`), and arbitrary 3D parallelepiped deformations (`Box::fromCellMatrix` / `from_cell_matrix`, `Box::fromLatticeVectors` / `from_lattice_vectors`, `Box::applyDeformationGradient` / `apply_deformation_gradient`, `Box::deformedBy` / `deformed_by`, `Box::withSimpleShear` / `with_simple_shear`, `Box::simpleShearDeformationGradient` / `simple_shear_deformation_gradient`, `Box::adjustPositionsTo` / `adjust_positions_to`, `Box::adjustVectorsTo` / `adjust_vectors_to`).
    - `Box::handlePBC` (`apply_pbc`) and `Box::getOffset` (`get_offset`) now compute exact 3D Voronoi / Wigner–Seitz minimum-image vectors via 3D LLL + greedy Minkowski lattice reduction instead of single-axis un-shearing, returning the true Euclidean minimum-image displacement even at cell corners and large shear strains ($|\gamma| > 0.5$).
    - `Box::isSheared` (`is_sheared`) now returns `!isOrthogonal()` (true for any non-orthogonal cell), whereas legacy `getShearDirection` / `getShearMagnitude` return `-1` / `0.0` unless the cell has a single cyclic shear entry (`XY`, `YZ`, or `ZX`); `Box::getL(i)`, `getLowL(i)`, and `getHighL(i)` now reject negative indices (`std::invalid_argument`), and `Box::isValidOffset` rejects non-finite offsets and non-positive/non-finite precision.
    - Added strongly-typed `ShearPlane` (`XY`, `YZ`, `ZX`, `XZ`, `YX`, `ZY`) and `Axis` (`X`, `Y`, `Z`) scoped enums (`enum.Enum` in Python).
    - Changed `Box` Cereal binary serialization layout to store `(loCoords, cellMatrix)` (also changing Cereal archive compatibility for `Universe`, `EigenNeighbourList`, `MEHPNetwork`, `MEHPSimulator` v2, and `DPDSimulator` v8); Python `Box` `pickle` now emits 12-tuples `(origin..., H...)` while retaining deserialization compatibility with legacy 6- and 8-tuples.
  - **I/O Parsers, `DataFileWriter` & `LammpsAtomStyle`**:
    - Extracted `AtomFieldDescriptor` and style-descriptor helpers (`getAtomStyleDescriptor`, `buildHybridAtomStyleDescriptor`, `resolveAtomStyleDescriptor`) from `DataFileParser` into `utils/LammpsAtomStyle.h` (`namespace pylimer_tools::utils`), and moved `DataFileWriter` implementation out of `DataFileWriter.h` into `DataFileWriter.cpp`.
    - `DataFileParser` (`DataFileReader`) and `DumpFileParser` (`DumpFileReader`) now parse non-zero triclinic tilt factors (`xy xz yz` in data files and `ITEM: BOX BOUNDS xy xz yz` bounding-box bounds plus triclinic fractional `xs`/`ys`/`zs`/`xsu`/`ysu`/`zsu` coordinates in dump files) instead of throwing `std::invalid_argument` on non-zero tilts; triclinic scaled dump coordinates require all three axes to be scaled (`std::invalid_argument` on mixed scaled/unscaled axes).
    - Replaced `DataFileWriter`'s ad-hoc per-style formatting with shared `AtomFieldDescriptor` column plans (`configAtomStyles` / `config_atom_styles` for `hybrid`, `configTdpdSpeciesCount` / `config_tdpd_species_count` for `tdpd`), throwing `std::out_of_range` when required style or custom `$property` vertex attributes are missing and `std::runtime_error` if a non-orthogonal box is not upper-triangular LAMMPS triclinic (`!isLammpsTriclinic()`).
  - **Simulators, `MEHPNetwork`, `MCUniverseGenerator`, `RouseBrownianSimulator` & `EigenNeighbourList`**:
    - Replaced `int` axis indices with `Axis` in `MEHPNetwork::findActiveStrandsInDir` (`find_active_strands_in_dir`), `MEHPNetwork::getGammaFactorsInDir` (`get_gamma_factors_in_dir`), `MEHPSimulator::getGammaFactorsInDir` (`get_gamma_factors_in_dir`), and `RouseBrownianSimulator::initializeLinearPositions` (`initialize_linear_positions`), and changed Python `RouseSolverType` from `enum.IntEnum` to `enum.Enum`.
    - Removed unused `crossLinkerType` (`crosslinker_type`) parameter from `MEHPNetwork::fromCrosslinkerUniverse` (`from_crosslinker_universe`) and `MCUniverseGenerator::getMEHPNetwork` (`get_mehp_network`).
    - Removed `MEHPNetwork::removePrimaryLoops` (`remove_primary_loops`), `MEHPNetwork::springCoordinateIndexA`, `MEHPNetwork::springCoordinateIndexB`, and `MEHPSimulator::configRemovePrimaryLoops` (`config_remove_primary_loops`); widened `MEHPNetwork::oldAtomIds` from `int` (`Eigen::ArrayXi`) to `long int` (`Eigen::Array<long int, Eigen::Dynamic, 1>`); made `MEHPNetwork` `L`, `box_halfs`, and `vol` read-only in Python; and changed `MEHPSimulator::getInitialCoordinates`, `getSpringContourLength`, `getSpringPartitions`, and `getStrandContourLength` to return `const Eigen::VectorXd&`.
    - Tightened `MEHPSimulator::configMeanBondLength` and `configMeanSquaredBondLength` to require strictly positive (`> 0`) values, enforced finite displacement vectors in `setCurrentDisplacements`, changed `MEHPSimulator::getGamma()` to use the network's configured `defaultR02` (`b02 = -1.0`) instead of `1.0`, and made `RouseBrownianSimulator` move-only in C++ (deleting copy construction/assignment in favor of lazy `std::unique_ptr` solver instances).
    - Partitioned `EigenNeighbourList` and `EntanglementDetector`'s `StrandSpatialGrid` in LLL/Minkowski-reduced fractional space (`getReducedCellMatrix` / `getReducedPerpendicularThicknesses`), lowering `EigenNeighbourList`'s `maxAllowedBuckets` cap from $10^8$ to $2 \times 10^6$ cells.
- **Correctness, Performance, Bindings & Examples**:
  - Fix `MEHPNetwork` slip-link minimum-partition cutoff (`computeMinAlpha`), primary-loop two-end crosslink hop candidate collection, same-strand vs. cross-strand spring merging, all-entangled ring contraction/validation, reversed dangling-strand entanglement placement in `fromCrosslinkerUniverse`, triclinic slip-link image realignment, `1 / vol` stress normalization, and active/clustered atom counting without double-counting merged entanglement links.
  - Ensure `MEHPSimulator` enforces 2D z-zeroing invariants across `deformTo` and `addSlipLinks`, restores `lastSolveResult` on solver exceptions while resetting `oneOverSpringPartitionUpperLimitUsed` across non-slip-link runs, preserves custom Python `evaluate_stress_tensor` overrides after clamped slip-link solves, and validates deserialized state.
  - Forward `rescaleAtomCoordinates` in `Universe::setBoxLengths` (`set_box_lengths`), support general triclinic boxes across `Atom` / `AtomGraphParent` unwrapping, `Universe::setBox`, `Universe::computeDxs/Dys/Dzs`, `Universe::hasInfiniteStrand`, `DPDSimulator` (`adjustPositionsTo` vs. `adjustVectorsTo` and single-pass `getHigherIndicesWithinCutoff` distance output), and `MCUniverseGenerator` (including triclinic/shifted box sampling, fixing uninitialized reads in blue-noise placement, and forwarding `crossLinkerType` in `getMEHPSimulator`).
  - Release the Python GIL across `RouseBrownianSimulator` stepping, `run`, and trajectory post-processing methods, expose `get_cg_tolerance` / `set_cg_tolerance` and `get_cg_max_iterations` / `set_cg_max_iterations`, use row-major sparse matrices for Conjugate Gradient solves, and document `RouseBrownianSimulator` free-space assumptions in `docs/assumptions.rst`.
  - Add multi-seed examples and precomputed caches for general 3D triclinic MEHP deformations & $SO(3)$ frame objectivity (`examples/force_balance/plot_general_deformation_modes.py`) and DPD large-strain simple shear & triclinic rheology (`examples/dpd_simulations/plot_dpd_shear_deformation.py`).

### Scoped Enums, Shear-Aware Neighbour Lists & PBC, Simulator Outputs, Non-Gaussian Mechanics & I/O Extensions
- **Breaking Changes**:
  - **Strongly-Typed Scoped Enums (`enum class`) & `StringUtils` Namespace Cleanup**:
    - Converted `AtomStyle`, `ReadableDumpFileSections` (adding `NONE` and `hasFlag`, with bitwise operators), `ComputedIntValues` (`toIndex`), `ComputedDoubleValues` (`toIndex`), and `DPDPerformanceSections` from unscoped `enum` to `enum class` in C++.
    - Moved `to_string` overloads (`std::string`, `std::string_view`, `const char*`, `Eigen::Vector3d`, `std::pair<T1, T2>`) and `duration_to_string` out of `namespace std` into `namespace pylimer_tools::utils`, and changed `getAtomStyleString` to throw `std::invalid_argument` on unknown enumerators (matching `getAtomStyleFromString`).
    - `parseNumericToken` and `CsvTokenizer::get<T>` now reject non-finite (`nan`/`inf` by default via `FloatParsePolicy::FINITE_ONLY`), overflowing, hex-float, and partially-consumed or negative-unsigned tokens while flushing decimal subnormal underflow to signed `0.0`; unspecialized `CsvTokenizer::get<OUT>` now triggers a compile-time `static_assert` instead of throwing at runtime.
  - **I/O Parsers (`DataFileParser` / `DataFileReader`, `DumpFileParser` / `DumpFileReader`, `UniverseSequence`)**:
    - Replaced `DataFileParser::read(filePath, atomStyle, atomStyle2, atomStyle3)` with `(filePath, atomStyle, atomStyle2 = NONE, atomStyle3 = NONE, defaultTdpdSpeciesCount = 2)` and `(filePath, const std::vector<AtomStyle>& atomStyles, defaultTdpdSpeciesCount = 2)`, supporting arbitrary `hybrid` sub-style counts in LAMMPS declaration order and configurable `tdpd` species counts; widened `UniverseSequence::setDataFileAtomStyle` (`set_data_file_atom_style`) and `pylimer_tools.io.read_lammps_output_file.read_data_file(..., atom_style=...)` to accept arbitrary `AtomStyle` sequences.
    - Renamed the hybrid `edpd` heat-capacity key in `DataFileParser::getAdditionalAtomData()` from `"edpd"` to `"edpd_cv"` (matching standalone `AtomStyle::EDPD` and `DataFileWriter`).
    - Enforced strict LAMMPS data file validation on declared section counts (`Atoms`, `Bonds`, `Angles`, `Dihedrals`), trailing tokens, inverted box bounds (`lo > hi`), non-zero `xy xz yz` triclinic tilt factors (`std::invalid_argument`), and rotational/electronic `Velocities` column counts (including when `Velocities` precedes `Atoms # <style>`).
    - Standardized `DumpFileReader` Python keyword arguments to snake_case (`frame_index`, `header_key`, `column_name` / `column_index`), added `size_t column` overloads (`getStringValuesForAt`, `getNumericValuesForAt`, `get_string_values_for_at`, `get_numeric_values_for_at`) and `forget_at`, and changed uppercase `ITEM: ATOMS` / `ITEM: ENTRIES` column tokens (e.g., `KE`, `PE`, `FX`) to be stored as columns under `"ATOMS"` / `"ENTRIES"` rather than concatenated into the header key.
    - `DumpFileParser` now throws `std::invalid_argument` (`ValueError` in Python) on missing column names in `getValuesForAt` / `getStringValuesForAt` / `getNumericValuesForAt`, unread or unknown header keys in `keyHasColumn`, and non-zero triclinic dump `BOX BOUNDS` tilt factors.
  - **`EigenNeighbourList` & Shear-Aware PBC (`Box`, `Atom`, `AtomGraphParent`)**:
    - Removed `EigenNeighbourList::DEFAULT_CUTOFF_SENTINEL` (`-1.0`) in favor of parameterless default-cutoff overloads of `getIndicesCloseToCoordinates` and `validateWhyNotIncluded`, and enforced initialization (`isInitialized()`), finite coordinate, and positive finite cutoff checks across all query and coordinate-reset methods.
    - Replaced `EigenNeighbourList`'s precomputed 27-neighbour table and `neighbourBucketSizes` array with on-the-fly shear-aware `BucketSpan` stencils and 32-bit CSR indices, changing its Cereal binary serialization layout.
    - Updated `Box::getOffset`, `Box::isValidOffset`, `Atom::getUnwrappedCoordinates` (`getUnwrappedX/Y/Z`), and `AtomGraphParent::getUnwrappedVertexCoordinates` to include the Lees–Edwards simple-shear shift ($\gamma n_{(d+1)\bmod 3} L_{(d+1)\bmod 3}$).
  - **Simulators & Force Evaluators (`OutputSupportingSimulation`, `MEHPSimulator`, `MEHPForceEvaluator`, `NonGaussianSpringForceEvaluator`, `DPDSimulator`)**:
    - Marked all `OutputSupportingSimulation` virtual state/observable getters, `DPDSimulator::validateState()`, and `DPDSimulator::validateNeighbourlist()` `const`; changed `writeRestartFile`, `readRestartFile`, and `configStepOutput` to accept `const &`; rejected unsupported `ComputedDoubleValues::MSD` in `configAutoCorrelatorOutput`; and scaled autocorrelation output `Step` lags by `useEvery`.
    - `NonGaussianSpringForceEvaluator` now multiplies spring energy, force, stiffness, and stress contributions by `kappa`, uses the exact analytical antiderivative of Cohen's Padé inverse Langevin force with a $C^2$-energy / $C^1$-force linear continuation above $|x| > 0.99999$ (matching `langevin_inv`), and rejects non-finite spring vectors across `MEHPForceEvaluator` implementations (updating `finite_extensibility_deformation_cache.npz`).
    - Changed `DPDSimulator.run_simulation` Python default `dt` from `0.06` to `None` (preserving the configured timestep from newly bound `config_time_step` / `config_timestep` unless overridden, and exposing `get_current_time`), updated `config_bond_formation` defaults (`bond_formation_dist` `1.0` -> `1.1`, `attempt_bond_formation_every` `50` -> `10`), changed `DPDSimulator::getUniverse` (`get_universe`) to export wrapped coordinates with integer image flags `(nx, ny, nz)`, `"vx"`/`"vy"`/`"vz"` vertex properties, and `A -> B` bond orientation, and bumped `DPDSimulator` Cereal archive version from `6` to `7` (retaining read compatibility with v6 restart files).
- **Correctness, Performance & Binding Improvements**:
  - Expose 17 additional `DataFileReader` topology and extra-atom-data getters in Python (`get_additional_atom_data`, `get_bond_ids`, `get_nr_of_angles`, `get_nr_of_angle_types`, `get_angle_*`, `get_nr_of_dihedral_angles`, `get_nr_of_dihedral_angle_types`, `get_dihedral_angle_*`), round-trip `NaN` on unset extra atom properties written by `DataFileWriter`, handle multi-coordinate (`xu` + `x`, `xs` + `x`) and omitted-`NUMBER OF ATOMS` / omitted-`BOX BOUNDS` dump trajectories in `DumpFileParser` and `UniverseSequence`, and store `(offset, length)` views in `CsvTokenizer` to eliminate per-token heap allocations.
  - Fix `EigenNeighbourList` asymmetric box-origin bucket mapping (`unsheared - lowL`), IEEE-754 boundary stencil rounding via `std::fma`, contiguous X-row CSR slice copying, and dynamic bucket coarsening up to $10^8$ cells; convert `EntanglementDetector`'s `StrandSpatialGrid` to a shear-aware flat CSR grid; and ensure `MCUniverseGenerator` initializes/refreshes `xlinkNeighbourList` when `MaxDistanceProvider` is configured before adding strands or when rescaling the box.
  - Add virtual `MEHPForceEvaluator::evaluateNetworkEnergyAndGradientUnchecked` (fusing energy and force evaluation in `NonGaussianSpringForceEvaluator`) and virtual `evaluateStressTensor` (`evaluate_stress_tensor` overridable in Python subclasses with zero-copy read-only NumPy views), support Python `pickle` on `HookeanForceEvaluator` and `NonGaussianSpringForceEvaluator`, wire RAII output session flushing and live `NonlinearOptimizationSolver` step displacements into `MEHPSimulator::run`, and parallelize OpenMP per-thread force zeroing and reduction in `DPDSimulator`.

### C++ I/O Parser Unification, Const-Correctness & Robustness Improvements (`DataFileParser`, `DumpFileParser`, `AveFileReader`, `StringUtils`)
- **Breaking Changes**:
  - **`DataFileParser` (`DataFileReader`)**:
    - All vector and map getters (`getAtomIds`, `getMoleculeIds`, `getAtomTypes`, `getAtomX`, `getAtomY`, `getAtomZ`, `getAtomNx`, `getAtomNy`, `getAtomNz`, `getMasses`, `getBondTypes`, `getBondFrom`, `getBondTo`, `getAngleTypes`, `getAngleFrom`, `getAngleVia`, `getAngleTo`, `getDihedralAngleTypes`, `getDihedralAngleFrom`, `getDihedralAngleVia1`, `getDihedralAngleVia2`, `getDihedralAngleTo`, `getAdditionalAtomData`, plus new `getBondIds`, `getAngleIds`, `getDihedralAngleIds`) are now `const`-qualified and return `const &` references instead of copies.
    - Calling `DataFileParser::read` on an already-used instance now resets previously parsed state instead of appending to prior data.
    - `DataFileParser` and `parseNumericToken` now strictly validate token boundaries, integer bounds, and exact field counts (with or without all 3 trailing image flags), raising `std::runtime_error` on mismatched `AtomStyle` formats (e.g., floating-point coordinates in integer type/molecule-ID columns) instead of partially consuming tokens and silently corrupting subsequent columns.
    - Removed private per-style `readAtom*` methods and `DataFileParser::parseTypesInLine` in favor of descriptor-driven `readAtomsSection` and shared `pylimer_tools::utils::parseTypesInLine` / `parseNumericToken`.
    - Removed the unused transitive `#include "../io/DataFileParser.h"` from `Atom.h`; translation units using `DataFileParser` must include `DataFileParser.h` directly.
  - **`AveFileReader`**:
    - `AveFileReader::getColumnNames()`, `getData()`, and `getFilePath()` now return `const &` references instead of by-value copies, and the `AveFileReader(const std::string&)` constructor is now `explicit`.
    - Header column names are now split on arbitrary whitespace rather than single `' '` characters (no longer producing empty `""` column names when headers contain multiple spaces or tabs).
  - **`DumpFileParser` (`DumpFileReader`) & `UniverseSequence`**:
    - `DumpFileParser::getLength()` now returns `0` (instead of `1`) for empty or comment-only dump files, and `DumpFileParser(const std::string&)` is now `explicit`.
    - Scaled dump coordinates (`xs`, `ys`, `zs`, `xsu`, `ysu`, `zsu`) in `DumpFileParser::readDumpFileSections` and `UniverseSequence` now include the lower box bound offset ($x = x_{\text{lo}} + x_s L_x$) per the LAMMPS specification instead of $x_s L_x$, and `UniverseSequence` preserves `low..high` box bounds from the data file when `BOX BOUNDS` is omitted from the dump file.
    - `DumpFileParser::hasKey`, `keyHasColumn`, `keyHasDirectionalColumn`, `getValuesForAt`, `getStringValuesForAt`, `getNumericValuesForAt`, and `getFilePath` now use `const std::string&`, and `keyHasColumn` / `keyHasDirectionalColumn` are now `const`-qualified.
    - Removed private `DumpFileParser::parseTypesInLine` in favor of `pylimer_tools::utils::parseTypesInLine`.
- **Correctness, Performance & Unification Improvements**:
  - Fix `DataFileParser` `Atoms # <style>` comment auto-detection (including `Atoms # hybrid <style1> <style2>`), which was previously stripped when `Atoms` followed `Masses`, and support optional `Masses` sections, arbitrary section ordering (including `Velocities` before `Atoms` and skipping `Coeffs`/`Impropers`/`Labels`), LAMMPS title-line skipping, and comment-safe section matching.
  - Replace `sscanf` and `std::stringstream` parsing across `DataFileParser`, `DumpFileParser`, and `AveFileReader` with validated `parseNumericToken` (checking token boundaries, integer bounds, and unsigned sign rejection), and optimize `DataFileParser::readVelocities` to a single-pass $O(1)$ fast path when velocity entries match `Atoms` order.
  - Eliminate redundant full-result copies in `DumpFileParser::readDumpFileSections` and `UniverseSequence`, preserve 64-bit `long int` atom IDs in `DumpFileParser::readDumpFileSections`, and handle CRLF line endings, missing trailing newlines, blank lines, and single-pass fresh autocorrelation in `AveFileReader`, `DataFileParser`, and `DumpFileParser`.
  - Unify `CsvTokenizer` constructors in `StringUtils.h` and fix `std::out_of_range` on empty or whitespace-only inputs.

### Unified MEHP Architecture (`MEHPSimulator`, `MEHPNetwork`, `MEHPSolver`, `MEHPForceEvaluator`)
- **Breaking Changes**:
  - **Unified Simulator (`MEHPSimulator`)**: Removed `MEHPForceRelaxation`, `MEHPForceBalance`, and `MEHPForceBalance2` (`MEHPForceRelaxation.h/.cpp`, `MEHPForceBalance.h/.cpp`, `MEHPForceBalance2.h/.cpp`). All phantom force relaxation, fixed-entanglement linear/nonlinear force balance, and sliding slip-link relaxation workflows are now unified in `MEHPSimulator` (`pylimer_tools_cpp.MEHPSimulator`).
  - **Canonical Network (`MEHPNetwork`)**: Removed `Network`, `ForceBalanceNetwork`, `SimplifiedBalanceNetwork`, `ForceBalance2Network`, `SimplifiedBalance2Network`, and `MEHPNetworkBuilders.h/.cpp`. Replaced by a single canonical `MEHPNetwork` (`pylimer_tools_cpp.MEHPNetwork`) with static builders `MEHPNetwork::fromUniverse` (`from_universe`), `MEHPNetwork::fromUniverseWithRandomEntanglements` (`from_universe_with_random_entanglements`), and `MEHPNetwork::fromCrosslinkerUniverse` (`from_crosslinker_universe`). All links are indexed uniformly in `[0, nrOfLinks)` and distinguished strictly by `linkIsEntanglement` (`link_is_entanglement`) rather than index-range assumptions.
  - **Stateless Force Evaluators (`MEHPForceEvaluator`, `HookeanForceEvaluator`)**:
    - Renamed `SimpleSpringMEHPForceEvaluator` to `HookeanForceEvaluator` (`pylimer_tools_cpp.HookeanForceEvaluator`).
    - Redesigned `MEHPForceEvaluator` as a stateless constitutive interface (`isLinear` / `is_linear`, `getKappa` / `get_kappa`, `evaluateSpringEnergy` / `evaluate_spring_energy`, `evaluateSpringForce` / `evaluate_spring_force`, `evaluateSpringStiffness` / `evaluate_spring_stiffness`, `evaluateStressContribution` / `evaluate_stress_contribution`, `evaluateNetworkEnergyAndGradient` / `evaluate_network_energy_and_gradient`, `evaluateStressTensor` / `evaluate_stress_tensor`). Removed mutable `setNetwork` and `prepareForEvaluations` lifecycle hooks.
  - **Typed Solver Strategies & Configs (`MEHPSolver`)**:
    - Replaced ad-hoc `runForceRelaxation` / `run_force_relaxation` flag overloads with interchangeable `MEHPSolver` strategies (`LinearSystemMEHPSolver`, `SlipLinkRelaxationSolver`, `NonlinearOptimizationSolver`), typed solver configurations (`MEHPLinearSolverConfig`, `MEHPSlipLinkSolverConfig`, `MEHPNonlinearSolverConfig`), and a unified diagnostic result (`MEHPSolveResult`) passed to or returned from `MEHPSimulator::run`.
    - Added strongly-typed `EntanglementMode` (`NONE`, `MERGED_LINKS`, `SPRING`), `SlipMode` (`FIXED`, `SLIDING`), and `NLoptAlgorithm` (`LD_MMA`, `LD_LBFGS`, `LD_SLSQP`, `LD_TNEWTON`, `LD_TNEWTON_RESTART`, `LD_TNEWTON_PRECOND`, `LD_TNEWTON_PRECOND_RESTART`, `LD_VAR1`, `LD_VAR2`, `LN_SBPLX`, `LN_BOBYQA`, `LN_NELDERMEAD`, `LN_COBYLA`, `LN_NEWUOA`, `LN_NEWUOA_BOUND`, `LN_PRAXIS`, `GN_DIRECT`, `GN_CRS2_LM`, `GD_STOGO`) enums in place of boolean flags (`entanglements_as_springs`, `disable_slipping`) and raw algorithm strings.
  - **`MCUniverseGenerator` MEHP Factory Methods**: Replaced `getForceBalance` (`get_force_balance`), `getForceBalance2` (`get_force_balance2`), `getForceRelaxation` (`get_force_relaxation`), `convertToForceBalanceNetwork`, `convertToForceBalance2Network`, and `convertToForceRelaxationNetwork` with `getMEHPNetwork` (`get_mehp_network`) and `getMEHPSimulator` (`get_mehp_simulator`).

### Python Correctness, Type Safety, I/O & DataFrame Optimization Improvements
- **Breaking & Behavioral Changes**:
  - `pylimer_tools.io.extract_thermo_data.read_one_group`: Now returns an in-memory `Optional[io.StringIO]` buffer (or `None` when no data was read) instead of writing a temporary file to disk and returning its file path string (or `""`).
  - `pylimer_tools.utils.optimize_dataframe.reduce_mem_usage`:
    - Floating-point columns are now downcast at most to `np.float32` (no longer to `np.float16`, avoiding severe precision loss) and use inclusive (`>=` / `<=`) bounds checks.
    - Integer columns now use inclusive (`>=` / `<=`) bounds checks so exact boundary values (e.g., `-128`, `127`, `0`, `255`) are downcast to the tightest matching integer type.
    - Boolean and `timedelta64` columns are now preserved instead of being coerced to integers or `category` when `obj_to_category=True`.
  - `pylimer_tools.calc.miller_macosko_theory.predict_number_density_of_junction_points` & `predict_number_density_of_network_strands`: Added `crosslinker_number_density` and `b2` parameters. Calling either function without `crosslinker_number_density` now emits a `DeprecationWarning` for the legacy `weight_fractions[crosslinker_type]` fallback.
  - `pylimer_tools.io.unit_styles.UnitStyle`: Accessing an unknown attribute via `__getattr__` now raises `AttributeError` instead of returning `None`. For `"lj"` unit styles, `"density"` is now expressed in `"g/(nanometer^3)"` and `"distance"` / `"energy"` use per-instance `Quantity` values rather than redefining global `sigma` and `eps` units on the shared `UnitRegistry`.
  - Removed `sys.path.append(os.path.dirname(__file__))` side effects from `pylimer_tools`, `pylimer_tools.calc`, `pylimer_tools.io`, and `pylimer_tools.utils` package `__init__.py` files.
- **Polymer Physics & Structure Analysis Fixes (`pylimer_tools.calc`)**:
  - Fix `compute_topological_factor` in `mehp_utilities.py` not to overwrite the `b=None` argument across molecules after the first molecule in a loop.
  - Handle monofunctional chains ($f = 1$) and solvent ($f = 0$) in `compute_weight_fraction_of_backbone`, make `temperature` optional in `compute_entanglement_modulus`, use `scipy.optimize.root_scalar(..., method="brentq")` over `[p_gel, p_max]` in `predict_p_from_w_sol`, and compute `p_f_a_out` and `p_f_b_out` together in a single `compute_miller_macosko_probabilities` call in `miller_macosko_theory.py`.
  - Convert `mw_monofunctional` to `mw_bifunctional.units` before computing weight fractions in `stoichiometric_relationships.compute_weight_fractions`.
  - Avoid mutating caller-supplied `ignore_types` in `compute_stoichiometric_imbalance`, guard against zero reactive sites and solvent/crosslinker misclassification in `compute_fraction_of_bifunctional_reactive_sites`, check all networks in `compute_mean_end_to_end_vectors`, use `Universe.determine_effective_functionality_per_type()` in `compute_effective_crosslinker_functionality`, and fall back to default mass `1.0` when atom masses are unset in `measure_weight_fraction_of_dangling_chains`.
- **I/O, Caching, Data Utilities & CLI (`pylimer_tools.io`, `pylimer_tools.utils`, `CSVSplitter.h`)**:
  - Support `os.PathLike` (e.g., `pathlib.Path`) across file readers (`extract_thermo_data`, `read_lammps_output_file`, `read_pylimer_tools_output_file`) and `cache_utility` (`do_cache`, `load_cache`, `get_cache_file_name`, `is_current_cache`).
  - Fix `CSVSplitter::splitCSV` not to leak an unused temporary file on empty inputs or before the first section, and guard against empty token vectors.
  - Fix `Parameters.__init__` in `bead_spring_parameter_provider.py` not to mutate the caller's dictionary or fail when optional `C_inf` is omitted, and use `unit_style.distance` for `<b>` in `get_kg_lj_parameters_for_polymer`.
  - Cache `load_everaers_et_al_data()` with `functools.lru_cache`, support slices and negative indices on `PolymerDataFrame`, and handle `head(0)` / `tail(0)` in `polymer_data.py`.
  - Wire up `use_cache` in `read_averages_file` and build the `read_sectioned_averages_file` `DataFrame` in a single pass.
  - Handle `tail_n == 0` for sequence inputs in `get_tail`, guard `unify_data_stepsizes` against single-row or zero-step inputs, and support `string` dtype and optional `datetime_features` in `optimize_objects` / `optimize`.
  - Add `--parameter-type` CLI option to `pylimer-analyse-networks` and use `universe.compute_bond_length_stats()` in `generate_network.py`.

## v0.7.0

### Normal Mode Analysis Refactor, Approximate Spectral Methods & Zero-Copy Internals
- **Approximate Spectral Methods & Typed Solver Configs (`NormalModeAnalyzer`, `NormalModeSpectrum`)**:
  - Add Stochastic Lanczos Quadrature (`SLQConfig`), Hybrid exact low-mode + deflated SLQ (`HybridConfig`), and Kernel Polynomial Method (`KPMConfig`) approximate spectral methods to `NormalModeAnalyzer`, with `ComputeBackend` (`AUTO`, `CPU`, `METAL`, `CUDA`) dispatch.
  - Refactor `NormalModeAnalyzer` to return `NormalModeSpectrum` objects and accept typed solver configuration structs instead of mutating internal eigenvalue/eigenvector state.
  - Add `NormalModeSolver::CUDA` enum entry and update Python bindings (`calculations.cpp`, `simulations.cpp`) and type stubs (`src/pylimer_tools_cpp-stubs/__init__.pyi`).
- **Zero-Copy C++ Internals & Direct Strand Discovery**:
  - Refactor C++ internals across `AtomGraphParent`, `Universe`, `UniverseSequence`, `MEHPForceBalance`, `MEHPForceBalance2`, `MEHPNetworkBuilders`, `RouseBrownianSimulator`, `EntanglementDetector`, `ResistanceDistanceAnalysis`, `NormalModeAnalyzer`, and I/O parsers (`AveFileReader`, `DataFileParser`, `DumpFileParser`) for zero-copy views, direct strand discovery, and cleaner indexing.
  - Reduce compiler warnings across C++ sources.
- **Solver Robustness, Build System & Examples**:
  - Robustify `gradientDescentHeavyBallBarzilaiBorwein` in `ExtraEigenSolvers.h` with adaptive sign-preserving BB step sizes (supporting negative-definite systems), adaptive momentum restart, blow-up backtracking, and cached residual norms.
  - Set default hidden symbol visibility in CMake, forward `PYLIMER_WASM_*_FLAGS` for Pyodide/WASM builds, and honor `CMAKE_BUILD_TYPE` in `setup.py`.
  - Add KPM vs. exact normal mode analysis example (`examples/normal_mode_analysis/plot_kpm_vs_exact_pdms.py`), rename NMA example helper modules to avoid Sphinx-Gallery `sys.modules` collisions, record device/CPU/RAM metadata in example caches (`examples/_example_cache.py`), and configure `sphinx_llm` in `docs/conf.py`.

## v0.6.0

### Unified Entanglement Sampling, Performance & Robustness Improvements
- **Unified On-Demand Entanglement Sampling (`EntanglementDetector`, `MCUniverseGenerator`)**:
  - Remove the analytical entanglement sampling approximation (`randomlyFindEntanglementsAnalytical` / `randomly_sample_entanglements_analytical`, `MCUniverseGenerator::sampleEntanglementsAnalytical` / `sample_entanglements_analytical`) and the `EntanglementSamplingMethod` enum (`parseEntanglementSamplingMethod`).
  - Unify `MCUniverseGenerator::sampleEntanglements` (`sample_entanglements`) with on-demand Brownian-bridge bounding-box sampling (`sampleEntanglementsOnDemand`), removing the redundant `method` parameter from `MCUniverseGenerator::sampleEntanglements`, `getForceBalance`, and `getForceBalance2`.
  - Add `(const Box&, const CrosslinkerUniverse&, ...)` and `(const CrosslinkerUniverse&, const Box&, ...)` overloads to `randomlyFindEntanglements` (`randomly_sample_entanglements`) that delegate directly to `randomlyFindEntanglementsOnDemand`.
  - Enforce spatial uniformity in `randomlyFindEntanglementsOnDemand` via micro-batched candidate search (`BATCH_SIZE = 256`) and exact degree-2 internal bead and bond counting across crosslinked, dangling, free, and primary-loop strands (including shortest-path loop distance cutoffs and immediate marking of isolated candidate-free beads).
  - Fix bifunctional crosslink entanglement-sandwich detection in `MEHPForceBalance2::findActiveStrands` when entanglements are modeled as split springs (`entanglementsAsSprings = true`).
- **Non-Throwing Atom Lookups & Allocation-Free Metadata Extraction (`Universe`, `MEHPForceBalance2`, `MEHPForceRelaxation`, `RandomWalk`)**:
  - Add `Universe::tryGetIdxByAtomId` (`std::optional<size_t>`) and adopt it in `Universe::addBonds` and `MEHPForceBalance2::extractUniverseMetadata` to avoid throwing and catching `std::invalid_argument` on missing atom IDs during bond validation and cluster metadata extraction.
  - Eliminate transient `Eigen::VectorXd` heap allocations in `Universe::computeDanglingAtoms`.
  - Replace raw `new[]` / `delete[]` buffer management with RAII `std::vector<double>` in `MEHPForceRelaxation::getResiduals`.
  - Guard against zero variance (`std <= 0`) in `doRandomWalkChain` to avoid constructing invalid `std::normal_distribution<double>(0.0, 0.0)`.
- **Force Balance Examples Modularization & PDMS RVE Example (`examples/force_balance/`)**:
  - Extract reusable study runners (`examples/force_balance/_study_runners.py`) and plotting utilities (`examples/force_balance/_plotting.py`) shared across `plot_entanglement_sampling_comparison.py`, `plot_polydispersity_study.py`, and `plot_sampling_cutoff_effect.py`.
  - Add PDMS representative volume element (RVE) example (`examples/force_balance/plot_representative_volume_pdms.py`) with precomputed cache (`representative_volume_pdms_cache.npz`).
- **Code Quality & Warning Fixes**:
  - Fix compiler warnings and review findings across C++ entities, I/O parsers, simulators, and utilities.

### Deterministic Per-Strand Seeds, Streaming Statistics & Unified Network Builders
- **Deterministic Per-Strand Bead Realization (`CrosslinkerUniverse`, `EntanglementDetector`, `MCUniverseGenerator`)**:
  - Add per-strand deterministic PRNG seeds (`CrosslinkerUniverse::strandSeeds`, populated via `MCUniverseGenerator::strandSeedRng`) and public `sampleStrandBeadsOnDemand` (`sample_strand_beads_on_demand`), ensuring that `MCUniverseGenerator::getUniverse() const`, `randomlyFindEntanglementsOnDemand`, and streaming statistics realize identical bead coordinates without mutating generator state.
  - Preserve 1-bead free chains and record `toXlink = fromXlink` on `PRIMARY_LOOP` chains in `Universe::toCrosslinkerUniverse` and `Universe::identifyActiveAtoms`.
  - Fix primary-loop closure handling (`closeLoop = true` and clamping floating-point residuals on non-winding closed loops) in `Molecule::computeEndToEndVectorWithDerivedImageFlags` and `Molecule::computeEndToEndDistanceWithDerivedImageFlags`.
- **Streaming Statistics & Topological Queries (`CrosslinkerUniverseStats`, `MCUniverseGenerator`, `Universe`)**:
  - Add `CrosslinkerUniverseStats` (`StrandCategory`, `BondLengthStats`, `EndToEndStats`, `classifyStrand`, `computeBondLengthStats`, `computeEndToEndStats`, `countAtomTypes`, `countAtomsByDegree`, `determineEffectiveFunctionalityPerType`, `computeStrandBondCounts`), enabling streaming $O(1)$-strand-memory bond-length and end-to-end vector/distance statistics and $O(N_{\text{xlinks}} + N_{\text{strands}})$ topological degree/functionality queries on `MCUniverseGenerator`, `CrosslinkerUniverse`, and `Universe` without materializing a `Universe` or decomposing molecules.
  - Unify `Universe::computeMeanEndToEndDistance`, `Universe::computeMeanSquareEndToEndDistance`, `Universe::computeMeanBondLength`, and `Universe::computeMeanSquaredBondLength` to delegate to `computeEndToEndStats` and `computeBondLengthStats`, and reuse `cachedChainsWithCrosslinker_` in `Universe::computeEndToEndDistances`.
- **Unified MEHP Network Builders (`MEHPNetworkBuilders`)**:
  - Extract shared `buildForceRelaxationNetwork`, `buildForceBalanceNetwork`, and `buildForceBalance2Network` builders (`MEHPNetworkBuilders.h` / `MEHPNetworkBuilders.cpp`), eliminating duplicated network construction logic in `MCUniverseGenerator`.
  - Add direct `(const Box&, const CrosslinkerUniverse&, ...)` constructors to `MEHPForceRelaxation`, `MEHPForceBalance`, and `MEHPForceBalance2` (and expose them in Python bindings).

## v0.5.0

### OpenMP Parallelization, Thread-Safety & Build Optimizations
- **OpenMP Configuration & macOS `libomp` Discovery (`vendor/openmp.CMakeLists.cmake`, `setup.py`)**:
  - Automatically detect Homebrew `libomp` on macOS with Clang/AppleClang (`OpenMP_ROOT`, `brew --prefix libomp`, `/opt/homebrew/opt/libomp`, `/usr/local/opt/libomp`) and unify OpenMP configuration across `pylimer_tools` and `test_sources`.
  - Include `openmp.CMakeLists.cmake` before LAPACKE/BLAS discovery to ensure `FindBLAS` does not probe OpenMP without Homebrew hints, and purge any stale LLVM `libomp` cache entries to prevent `OMP: Error #15` duplicate runtime conflicts with Homebrew's `openblas`.
  - Enforce full-path linking to Homebrew's `libomp.dylib` on imported `OpenMP::OpenMP_CXX` / `OpenMP::OpenMP_C` targets to prevent linker flags from searching conflicting LLVM library directories.
  - Automatically forward detected Homebrew `libomp` paths from `setup.py` during Python extension builds.
  - Include `<omp.h>` in `ExtraEigenTypes.h` when `OPENMP_FOUND` is enabled and add Catch2 unit tests for OpenMP `Eigen::VectorXd` and `Eigen::Matrix3d` parallel reductions.
- **Parallelized Algorithms & Thread-Safety**:
  - Parallelize `NormalModeAnalyzer::computeChebyshevMomentsKPM` across Rademacher trace estimation vectors with deterministic pre-generated random vectors and OpenMP `Eigen::VectorXd` reductions.
  - Parallelize `ResistanceDistanceAnalysis::computeAllPairsEffectiveResistance` and `computeKirchhoffIndex`.
  - Parallelize `RouseBrownianSimulator::computeMSD`, `computeCenterOfMassMSD`, and `computeEndToEndAutocorrelation` over lag times $\tau$.
  - Parallelize `Universe::countAtomsInSkinDistance` and `UniverseSequence::computeDistanceFromToAtoms` / `computeVectorFromToAtoms`.
  - Add thread-private PRNGs (`threadRNGs`, `initThreadRNGs`) and persistent thread count configuration (`setNumOmpThreads`, `getNumOmpThreads`) in `DPDSimulator` to eliminate data races on `std::mt19937` during multi-threaded pair-force evaluation.
  - Fix missing `totalMass` reduction clause in `Molecule::computeRadiusOfGyration` and add loop size guards (`if (...)`) to avoid OpenMP overhead on small inputs.
- **Build System & CI Workflows**:
  - Propagate `EIGEN3_INCLUDE_DIRS` from `Eigen3::Eigen` target properties in `vendor/eigen.CMakeLists.cmake` and link `Eigen3::Eigen` directly in `tests/CMakeLists.txt`.
  - Optimize GitHub Actions workflows with path triggers, `ccache`, Ninja build generator, and conditional C++ test execution (`RUN_CPP_TESTS`) when only Python files are modified.

### Analytical & On-Demand Brownian-Bridge Entanglement Sampling & Universe-Free Force Balance
- **Analytical & On-Demand Entanglement Detection (`EntanglementDetector`)**:
  - Implement `randomlyFindEntanglementsAnalytical` (`randomly_sample_entanglements_analytical`) to probabilistically sample spatial slip-links directly on a `CrosslinkerUniverse` using conditional Brownian-bridge and random-walk Gaussian distributions between crosslinker anchors without instantiating explicit 3D bead coordinates or constructing an intermediate `Universe`.
  - Implement `randomlyFindEntanglementsOnDemand` (`randomly_sample_entanglements_on_demand`) using per-strand 3D bounding boxes (AABB) with periodic `EigenNeighbourList` culling and on-demand deterministic Brownian-bridge bead resampling (backed by a lightweight LRU `StrandCache`), matching discrete multi-bead chain conformations at $O(N_{\text{strands}})$ memory footprint.
  - Add `EntanglementSamplingMethod` enum (`ANALYTICAL`, `ON_DEMAND`, `BOUNDING_BOX`, `DISCRETE`) and string parsing (`"analytical"`, `"on_demand"`, `"bounding_box"`, `"discrete"`) for unified sampling dispatch.
  - Add `EntanglementFilteringMode` enum (`NONE`, `OMIT_INACTIVE`, `PRUNE_UPFRONT`) and string/boolean parsing across discrete (`randomlyFindEntanglements`), analytical (`randomlyFindEntanglementsAnalytical`), and on-demand (`randomlyFindEntanglementsOnDemand`) entanglement samplers as well as `MCUniverseGenerator::sampleEntanglements*`.
  - Add shared 2-core topological leaf peeling (`peelTopologicalLeaves`, `peelTopologicalLeavesDetailed`, `peel_topological_leaves`) and `Universe` topology helpers (`Universe::toCrosslinkerUniverse`, `Universe::peelTopologicalLeaves`, `Universe::identifyActiveAtoms`) to iteratively prune dangling chain ends, soluble components, and degree-$\le 1$ dead-end subtrees.
  - Unify `randomlyFindEntanglements` and `randomlyFindEntanglementsV2` using `EigenNeighbourList` and remove the legacy `NeighbourList` class (`NeighbourList.h` / `NeighbourList.cpp`), migrating `Universe::countAtomsInSkinDistance` and `MEHPForceBalance::randomlyAddSliplinks` to `EigenNeighbourList`.
  - Optimize discrete `randomlyFindEntanglements`: replace the full graph copy and `LazyDistanceMatrix` (removing the now-unused `LazyDistanceMatrix.h`) with $O(N_{\text{atoms}})$ strand topology labeling (`StrandTopology` with `strandId`, `posInStrand`, `distToEnd`, and cyclic ring support) for $O(1)$ `sameStrandCutoff` checks and an epoch-stamped bounded BFS fallback near crosslinkers, use incremental Fisher-Yates candidate sampling, and query raw stored vertex coordinates directly (`AtomGraphParent::getVertexCoordinates`, also adopted in `AtomGraphParent::getAssumedVertexCoordinates` and `Universe::countAtomsInSkinDistance`).
  - Introduce `StrandPairEntanglements` structure to store sampled strand indices, contour fractions ($\alpha_1, \alpha_2$), bead indices, and 3D coordinates, with `toAtomPairEntanglements` mapping directly to discrete atom pairs.
- **Universe-Free Network Mapping (`MCUniverseGenerator`)**:
  - Add `MCUniverseGenerator::sampleEntanglements` (with `method` dispatch), `sampleEntanglementsAnalytical`, and `sampleEntanglementsOnDemand` to sample entanglements directly from the generator's internal `simplifiedUniverse` (`CrosslinkerUniverse`).
  - Add `MCUniverseGenerator::getForceBalance` and `MCUniverseGenerator::getForceBalance2` overloads taking `StrandPairEntanglements` or sampling parameters (including `method`) directly, bypassing full bead generation and reducing peak resident memory (RSS) by 80% to over 90% on large networks.
  - Add `MCUniverseGenerator::convertToForceBalanceNetwork` and `MCUniverseGenerator::convertToForceBalance2Network` supporting both merged static entanglement links and split entanglement springs.
  - Expose `MCUniverseGenerator::getCrosslinkerUniverse` and `MCUniverseGenerator::getBox` in Python bindings.
- **Universe-Independent Force Balance Solvers (`MEHPForceBalance` & `MEHPForceBalance2`)**:
  - Extend `MEHPForceBalance::randomlyAddSliplinks` to support analytical entanglement sampling when initialized without a full `Universe` (`universe.getNrOfAtoms() == 0`).
  - Implement `MEHPForceBalance2::extractNetworkMetadata` to infer total atom count, cluster topology, and active/soluble weight fractions directly from network connectivity when initialized without a `Universe`.
  - Expose `get_active_weight_fraction` in Python bindings for both `MEHPForceBalance` and `MEHPForceBalance2`.
  - Expose `Universe::clearCaches` (`clear_caches`) in Python bindings to reclaim decomposed molecule and cluster cache memory.
- **Documentation & Benchmarks**:
  - Add comprehensive Sphinx-gallery example `examples/force_balance/plot_entanglement_sampling_comparison.py` comparing memory scaling, runtime, contour distributions, and network shear modulus across conversions between discrete, on-demand bounding-box, and analytical methods, with accompanying precomputed benchmark cache.
  - Update `examples/force_balance/plot_polydispersity_study.py` and `examples/force_balance/plot_sampling_cutoff_effect.py` to use `MCUniverseGenerator.get_force_balance2` and `sample_entanglements` with `EntanglementSamplingMethod.ON_DEMAND`, eliminating unnecessary `Universe` instantiation.


### Automatic Solver Selection Optimizations
- **NormalModeAnalyzer**:
  - Fix `NormalModeSolver::AUTO` to only select `SPARSE_SLICING` when `!includeEigenvectors && n > 5000` (previously selected sparse slicing for $n > 2000$ even when eigenvectors were requested, triggering redundant eigenvalue bisection followed by dense fallback diagonalization).
  - Raise dense-to-sparse eigenvalue threshold to $n = 5000$ where dense LAPACK (`LAPACKE_dsyevr` MRRR) is up to ~29x faster than sparse slicing and fits in < 200 MB RAM, while preserving sparse slicing for large scales ($N > 55,000$, where dense matrix allocation requires $> 24$ GB RAM).
  - Automatically accelerate `computeEffectiveSpectrumKPM` and `computeDensityOfStatesKPM` via `computeChebyshevMomentsKPMMetal` when Metal GPU acceleration is available (> 25x speedup for large systems), falling back seamlessly to CPU when unavailable.
- **MEHPForceBalance2**:
  - Always default `SLESolver::DEFAULT` and `SLESolver::AUTO` to `SLESolver::CONJUGATE_GRADIENT` with automatic non-convergence and breakdown fallback to `BiCGSTAB`, ensuring robust and optimal iterative performance across all network topologies (including networks with more links than nodes).
  - Add `SLESolver::AUTO` enum (`"auto"`) and Python string aliases (`"auto"`, `"default"`, `"cg"`).
  - Add adaptive solver fallback from `ConjugateGradient` to `BiCGSTAB` when CG reaches a configurable iteration threshold without converging (`configCGFallbackMaxIterations` / `getCGFallbackMaxIterations`, `wasCGFallbackTriggered`, `getEffectiveSolverChoice`, default `20000` iterations), and increase the default `max_iterations` in Python `run_force_relaxation` to `50000`.
  - Replace full `Universe` member storage in `MEHPForceBalance2` with lightweight pre-extracted atom and cluster metadata (`extractUniverseMetadata`, `getNrOfAtomsInUniverse`) and `const Universe&` `pybind11` constructor bindings, eliminating deep `Universe` copies on instantiation and repeated `getClusters()` decompositions in `countActiveClusteredAtoms`.
  - Allow `sle_solver` in Python `run_force_relaxation` to accept both `SLESolver` enum instances and string descriptors (`"auto"`, `"metal_cg"`, `"cg"`, etc.).
  - Fix `exitReason` handling in `METAL_CG` and `METAL_BARZILAI_BORWEIN` when constant vector is zero to correctly record `ExitReason::X_TOLERANCE`.

### Apple Silicon Metal GPU Acceleration
- Add Apple Silicon GPU acceleration via Apple Metal framework (`USE_METAL` option enabled by default on macOS):
  - **Normal Mode Analysis**:
    - Implement `computeAllEigenvaluesMetal` using parallel Jacobi rotations on Metal compute shaders.
    - Implement `computeChebyshevMomentsKPMMetal` for Kernel Polynomial Method (KPM) with custom Metal shaders for CSR sparse matrix-vector multiplication (SpMV), Chebyshev polynomial recurrence, and parallel reduction dot products (delivering over 25x speedup for large networks).
    - Add multi-RHS block-batched KPM Metal kernels (`batch_size = 4` with `float4` and `batch_size = 8` with `Float8`) to `computeChebyshevMomentsKPMMetal` to amortize sparse matrix memory reads across multiple Rademacher trace estimation vectors.
    - Add `NormalModeSolver.METAL` enum value and string option (`"metal"`, `"gpu"`) to `NormalModeAnalyzer.find_all_eigenvalues`.
    - Expose `compute_chebyshev_moments_kpm_metal` in Python bindings and type stubs.
  - **MEHP Network Force Relaxation**:
    - Add GPU-accelerated sparse linear equation solvers in `MetalForceBalanceSolver`:
      - `METAL_CG`: Conjugate Gradient SLE solver using Metal compute shaders.
      - `METAL_BARZILAI_BORWEIN`: Barzilai-Borwein two-point step size gradient descent solver using Metal compute shaders.
    - Add `SLESolver.METAL_CG` and `SLESolver.METAL_BARZILAI_BORWEIN` to `MEHPForceBalance2` and Python bindings.
    - **Performance & Stability Enhancements**:
      - SIMDgroup-cooperative SpMV kernel (`csr_spmv_coop8`) with 8 threads per row, coalesced memory access, and `simd_shuffle_down` reductions.
      - Adaptive SIMDgroup-cooperative 3-RHS SpMM kernels with 2, 4, or 8 threads per row (`csr_spmm_3rhs_coop2`, `csr_spmm_3rhs_coop4`, `csr_spmm_3rhs_coop8`, `spmvMetal3DCoop`, and `benchmarkCoopWidthsMetal`), automatically selecting the optimal width based on average node degree.
      - Degree-aware hybrid SIMDgroup SpMM work-queue (`spmvMetal3DHybrid`, `benchmarkHybridSpMVMetal`, `csr_spmm_3rhs_hybrid_low_coop2`, `csr_spmm_3rhs_hybrid_high_coop8`, `csr_spmm_3rhs_hybrid_high_coop16_stateless`) dispatching low-degree chain beads (`degree <= 3`) to `coop2` and high-degree crosslinkers to `coop8`/`coop16`.
      - Persistent `MTLBuffer` pooling in `MetalFBSBackend` to eliminate per-solve buffer allocation overhead.
      - GPU-resident batched iteration loops (20-25 steps per batch) evaluating step sizes and convergence on-device without CPU round-trips.
      - Translational zero-mode (center-of-mass) projection and algebraically pinned reference node solver (`solveSLEMetalCG3DPinned`, `pinnedNode` in `solveSLEMetalCG3D`) to eliminate rigid body drift in unanchored periodic networks and improve conditioning without COM projection passes.
      - Periodic gradient recomputation in Barzilai-Borwein batches, mixed-precision iterative refinement in `solveSLEMetalCG3D` for tight tolerances (`< 1e-5`), and automatic CPU double-precision fallback (`enableCpuFallback` in `solveSLEMetalCG` / `solveSLEMetalCG3D`) for ill-conditioned networks (`tolerance < 1e-6`).
      - Multi-RHS 3D Block-SpMV formulation: represent isotropic spring networks as an $N \times N$ scalar network Laplacian rather than a $3N \times 3N$ sparse matrix, achieving an exact $3\times$ matrix storage and memory bandwidth reduction with fused 3-RHS SpMM kernels (`csr_spmm_3rhs`, `csr_spmm_3rhs_coop8`), and extend the scalar $N \times N$ + 3-RHS formulation to CPU direct and iterative solvers in `MEHPForceBalance2`.
      - In-place CSR system matrix and RHS updates when strands break (`breakTooLongStrands` with `BrokenSpringRecord`) under `NO_SIMPLIFICATION`, with a configurable cumulative broken-spring rebuild threshold (`configInPlaceRebuildThreshold` / `getInPlaceRebuildThreshold`, default 15%) to trigger a clean CSR rebuild and symbolic re-factorization once dead structural zeros accumulate.
      - GPU-resident Jacobi (diagonal scaling) preconditioning (`bufInvDiag`, `pcg_apply_jacobi_and_dot_3d`), accelerating Conjugate Gradient convergence by 20%–40% on heterogeneous polymer networks.
      - Zero-copy end-to-end GPU relaxation step (`runGpuRelaxationStep`, `evaluateSpringStrainAndInactivityMetal`, `getGpuResidentCoordinates`) combining the GPU SLE solve and spring strain/inactivity evaluation on GPU-resident coordinates, skipping outer relaxation loops when no bonds break.
      - Pure SpMV benchmarking utility (`benchmarkSpMVMetal`) and standalone 3D SpMV verification (`spmvMetal3D`).
- Fix `ADD_ITERATIONS` assertion in `MEHPForceBalance2` when residual vector is zero.
- Add comprehensive Catch2 accuracy benchmarks and tests for Metal KPM, Jacobi, Conjugate Gradient, Barzilai-Borwein solvers, buffer pooling, and zero-mode projection with cross-platform build guards.

### Topological Resistance Distance & Rouse Brownian Dynamics
- Add `ResistanceDistanceAnalysis` (`pylimer_tools_cpp.ResistanceDistanceAnalysis`) for graph-Laplacian topological analysis:
  - Single-pair, batched multi-RHS (`computeEffectiveResistanceBatched`), and all-pairs effective resistance distance calculations with disconnected component support.
  - Level-3 BLAS (`dtrsm`) multi-column chunked triangular solves (`solveIdentityChunked` / `solve_identity_chunked` and `chunk_size` parameter in `computeAllPairsEffectiveResistance` and `computeMoorePenrosePseudoInverse`, default `128`).
  - Kirchhoff index (direct and spectral), Moore-Penrose Laplacian pseudo-inverse, node resistance centrality, and random-walk commute times.
  - Canonical topology factories (`createLinearChain`, `createRing`, `createComplete`, `createStar`).
- Add `RouseBrownianSimulator` (`pylimer_tools_cpp.RouseBrownianSimulator`, `RouseSimulationResult`, `RouseSolverType`) for implicit backward-Euler Rouse and Brownian dynamics simulations of polymer chains and spring networks:
  - Single scalar shifted-Laplacian factorization ($A = I + \Delta t (k/\gamma) L$) reused across all 3 spatial RHS columns (`DIRECT_LDLT`, `DIRECT_LLT`, `CONJUGATE_GRADIENT`).
  - Support for thermal noise, deterministic relaxation, external forces, and trajectory observables (bead MSD, center-of-mass MSD, end-to-end vector autocorrelation, radius of gyration, and potential energy).

## v0.4.1

### Build System & PyPI WebAssembly Toolchain
- Upgrade WebAssembly / Pyodide build toolchain to Pyodide 314 (`pyemscripten_2026_0_wasm32`), Python 3.14, and Emscripten 5.0.3 per PEP 783.
- Publish `pyemscripten` WebAssembly wheels directly to PyPI alongside native wheels and sdist, enabling direct in-browser installation (`micropip.install("pylimer-tools")`).
- Pass WebAssembly exception handling (`-fwasm-exceptions`) and forward toolchain configurations to vendor dependencies.
- Remove obsolete downstream `pyodide-recipes` sync automation now that PyPI directly hosts WebAssembly wheels.

### Normal Mode Analysis & Rheology
- Fix the rounding of near-zero eigenvalues in `NormalModeAnalyzer` (since v0.3.0), which could set the slowest non-zero mode to zero, e.g., return the eigenvalues 0, 0, 3 instead of 0, 3, 3 for a ring of three beads. This affected $G(t)$, $G'$, $G''$ and `get_nr_of_soluble_clusters`. `find_sparse_eigenvalues` could return zero instead of the largest requested eigenvalue.
- Add `NormalModeSolver` enum (`AUTO`, `DENSE_LAPACK`, `DENSE_EIGEN`, `SPARSE_SLICING`) and solver string selection to `NormalModeAnalyzer.find_all_eigenvalues`.
- Add connected component decomposition (`decompose_components`) with analytical solutions for simple linear Rouse chains and ring polymers.
- Implement sparse slicing eigenvalue solver (`SPARSE_SLICING`) based on Sylvester's Law of Inertia with `Eigen::SimplicialLDLT` and `Spectra::SymEigsShiftSolver`.
- Add Kernel Polynomial Method (KPM) for $O(N)$ spectral calculations without full matrix diagonalization:
  - `compute_chebyshev_moments_kpm`: Chebyshev moment computation with Rademacher stochastic trace estimation and Jackson damping kernel.
  - `compute_density_of_states_kpm`: continuous density of states (DOS) reconstruction.
  - `evaluate_stress_autocorrelation_kpm`: direct evaluation of stress autocorrelation $G(t)$ via Gauss-Chebyshev quadrature.
  - `evaluate_storage_modulus_kpm`: direct evaluation of storage modulus $G'(\omega)$ via Gauss-Chebyshev quadrature.
  - `evaluate_loss_modulus_kpm`: direct evaluation of loss modulus $G''(\omega)$ via Gauss-Chebyshev quadrature.
- Add comprehensive unit tests in Python and C++ covering all normal mode solvers, multigraph parallel bonds, component decomposition, and KPM viscoelastic moduli.

## v0.4.0

### Simulation & Physics
- Fix inverse Langevin approximation (`langevin_inv`) symmetry for negative displacements, ensuring restorative forces have the correct sign.
- Fix stress evaluation in `NonGaussianSpringForceEvaluator` to properly account for non-linear Langevin chain tension.
- Prevent division by zero and NaN in `evaluateForceSetGradient` and `csch` when spring distance is zero.
- Ensure safe move semantics and delete copy operations for `MEHPForceRelaxation` to prevent solver handle double-free.
- Fix periodic boundary validation in `Box::validateOffset` for negative displacement offsets.
- Prevent mutating input vectors in `median(Eigen::DenseBase)` and improve its performance with `std::nth_element`.
- Support empty networks and direct crosslinker bonds in `compute_topological_factor`.
- Optimize DataFrame memory reduction utility to only downcast numeric column types.

### Build System & Performance
- Performance: switch to divide-and-conquer `LAPACKE_dsyevd` in `NormalModeAnalyzer` when computing both eigenvalues and eigenvectors, significantly speeding up dense decomposition.
- Feature: add GPU-accelerated dense eigenvalue calculation via cuSOLVER (`computeAllEigenvaluesGPU`) with fallback to CPU if compiled without CUDA.
- Improve vendor dependency builds (`nlopt`, `cereal`, `igraph`, `spectra`) with forwarded architecture, sysroot, and compiler flags (`vendorForwardArgs.cmake`).
- Remove `-ffast-math` from high-performance compiler flags to avoid NaN and precision inconsistencies.
- Detect Ninja build generator via `ninja.BIN_DIR` and fix parallel build core allocation in `setup.py`.
- Link standard filesystem library conditionally via `STD_FS_LIB` rather than hardcoding `stdc++fs`.
- Clean up build-time requirements in `pyproject.toml`.

### Documentation & Examples
- Document missing modules: `analyse_networks`, `basic_lammps_structure_stats`, `displace_randomly`, `generate_network`, `bead_spring_parameter_provider`, `polymer_data`, and `stoichiometric_relationships`.
- Fix Sphinx configuration and nitpicky reference warnings; update intersphinx to include `scipy`.
- Standardize fixture path discovery across all example scripts (`examples/**/plot_*.py`) for standalone runs and Sphinx Gallery generation.
- Add comprehensive unit tests and regression tests for MEHP simulation, box offsets, and Eigen utilities.

## v0.3.16-v0.3.19

- New attempts to fix webassembly deployment
- Deployment improvements, in particular for manylinux

## v0.3.15

- Fix an issue (#8) where the bond_types could be in an invalid state.
- Improve compatibility with newer versions of pandas

## v0.3.14

Thank you to @jasonmulderrig for the contribution, see PR #7:

- Add the characteristic ratio to the bead-spring parameter provider 
- Fix some issues in the documentation, volumes being computed incorrectly in some examples

## v0.3.13

- Implement new utility methods in `pylimer_tools.calc.stoichiometric_relationships` in particular to help with the parameter `b2`
- Restructure Python tests a bit to better reflect the structure of the Python code
- Finally re-implement possibility to use Python functions for determining the forces in `MEHPForceRelaxation`
- Migrate to pybind11 v3

## v0.3.12

- More build system improvements

## v0.3.11

- Improve performance of webassembly by compiling SIMD
- (Possibly) improve deployment

## v0.3.10

- Documentation improvements
- Upgrade igraph to 1.0
- Fix an issue in `predict_p_from_w_sol`, which returned incorrect results for `w_sol = 0.`

## v0.3.7 - v0.3.9

- Build system improvements (include missing files in sdist) with objective to get [pyodide recipe](https://github.com/pyodide/pyodide-recipes/pull/349) working

## v0.3.7

- Build system improvements (incl. missing files in tarball)
- Improve the documentation of the MCUniverseGenerator
- Fix an issue where serialization to text files might not work

## v0.3.6

- Next attempt to improve CI (Windows did not properly read the version from git)
- Fix an issue where certain unit styles could not be queried anymore

## v0.3.5

- More build & deploy system improvements (we got wasm now!)
- Less expensive imports, use lazy importing of scipy
- Add method to add regularly spaced cross-linker chains in `MCUniverseGenerator`

## v0.3.4

- Build & deploy system improvements

## v0.3.3

- Enable switching between the unit types in the `generate_network` command
- (Possibly) fix compilation if Eigen3 is not installed

## v0.3.2

- Add methods to the `MCUniverseGenerator` to spawn star-like crosslinkers (`add_star_crosslinkers`) as well as link those to each other (`link_strands_to_strands_to_conversion`)
- Implement Python binding for the `MCUniverseGenerator`'s `link_strands_callback`, i.e., allow the Python users to stear and stop the cross-linking procedure
- Switch from `MEHPForceRelaxation` to `MEHPForceBalance2` internally of the `MCUniverseGenerator` to improve performance
- Allow `MEHPForceRelaxation` and `MEHPForceBalance2` to compute soluble fractions even when the Universe is empty

## v0.3.1

This version mainly fixes some issues in the CI.

## v0.3.0

This has become the new baseline version, since it's the first public version since the very first try to publish many years ago.
There are only breaking changes, compared to previous versions, such that a CHANGELOG has become useless.
Sorry for that, please enjoy the many new features by taking a look at the revised documentation.
