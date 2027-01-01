# pylimer_tools package

## Subpackages

* [pylimer_tools.calc package](pylimer_tools.calc.html.md)
  * [Submodules](pylimer_tools.calc.html.md#submodules)
  * [pylimer_tools.calc.miller_macosko_generalizations module](pylimer_tools.calc.html.md#module-pylimer_tools.calc.miller_macosko_generalizations)
    * [`AverageMolarMasses`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.AverageMolarMasses)
      * [`AverageMolarMasses.number_average`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.AverageMolarMasses.number_average)
      * [`AverageMolarMasses.weight_average`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.AverageMolarMasses.weight_average)
    * [`MixtureComposition`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.MixtureComposition)
      * [`MixtureComposition.a_species`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.MixtureComposition.a_species)
      * [`MixtureComposition.b_species`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.MixtureComposition.b_species)
      * [`MixtureComposition.p`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.MixtureComposition.p)
    * [`ReactiveSpecies`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies)
      * [`ReactiveSpecies.amount`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies.amount)
      * [`ReactiveSpecies.functionality`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies.functionality)
      * [`ReactiveSpecies.molar_mass`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies.molar_mass)
      * [`ReactiveSpecies.weight_average_molar_mass`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.ReactiveSpecies.weight_average_molar_mass)
    * [`UnequalReactivityProbabilities`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.UnequalReactivityProbabilities)
      * [`UnequalReactivityProbabilities.p_f_a_out`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.UnequalReactivityProbabilities.p_f_a_out)
      * [`UnequalReactivityProbabilities.p_f_b_out_fast`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.UnequalReactivityProbabilities.p_f_b_out_fast)
      * [`UnequalReactivityProbabilities.p_f_b_out_slow`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.UnequalReactivityProbabilities.p_f_b_out_slow)
      * [`UnequalReactivityProbabilities.q_fast`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.UnequalReactivityProbabilities.q_fast)
      * [`UnequalReactivityProbabilities.q_slow`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.UnequalReactivityProbabilities.q_slow)
    * [`compute_average_molar_masses()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.compute_average_molar_masses)
    * [`compute_mixture_probabilities()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.compute_mixture_probabilities)
    * [`compute_mixture_soluble_fraction()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.compute_mixture_soluble_fraction)
    * [`compute_mixture_stoichiometric_imbalance()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.compute_mixture_stoichiometric_imbalance)
    * [`compute_sol_composition()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.compute_sol_composition)
    * [`compute_unequal_reactivity_probabilities()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.compute_unequal_reactivity_probabilities)
    * [`predict_gelation_point_with_unequal_reactivity()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.predict_gelation_point_with_unequal_reactivity)
    * [`predict_mixture_gelation_point()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_generalizations.predict_mixture_gelation_point)
  * [pylimer_tools.calc.miller_macosko_theory module](pylimer_tools.calc.html.md#module-pylimer_tools.calc.miller_macosko_theory)
    * [`MillerMacoskoProbabilities`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.MillerMacoskoProbabilities)
      * [`MillerMacoskoProbabilities.p_f_a_out`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.MillerMacoskoProbabilities.p_f_a_out)
      * [`MillerMacoskoProbabilities.p_f_b_out`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.MillerMacoskoProbabilities.p_f_b_out)
    * [`ModulusDecomposition`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.ModulusDecomposition)
      * [`ModulusDecomposition.g_anm`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.ModulusDecomposition.g_anm)
      * [`ModulusDecomposition.g_mmt_entanglement`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.ModulusDecomposition.g_mmt_entanglement)
      * [`ModulusDecomposition.g_mmt_phantom`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.ModulusDecomposition.g_mmt_phantom)
      * [`ModulusDecomposition.g_pnm`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.ModulusDecomposition.g_pnm)
    * [`compute_entanglement_modulus()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_entanglement_modulus)
    * [`compute_extracted_modulus()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_extracted_modulus)
    * [`compute_junction_modulus()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_junction_modulus)
    * [`compute_miller_macosko_probabilities()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_miller_macosko_probabilities)
    * [`compute_modulus_decomposition()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_modulus_decomposition)
    * [`compute_probability_that_bifunctional_monomer_is_dangling()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_probability_that_bifunctional_monomer_is_dangling)
    * [`compute_probability_that_bifunctional_monomer_is_effective()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_probability_that_bifunctional_monomer_is_effective)
    * [`compute_probability_that_crosslink_is_dangling()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_probability_that_crosslink_is_dangling)
    * [`compute_probability_that_crosslink_is_effective()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_probability_that_crosslink_is_effective)
    * [`compute_probability_that_crosslink_with_degree_is_dangling()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_probability_that_crosslink_with_degree_is_dangling)
    * [`compute_trapping_factor()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_trapping_factor)
    * [`compute_weight_fraction_of_backbone()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_weight_fraction_of_backbone)
    * [`compute_weight_fraction_of_dangling_chains()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_weight_fraction_of_dangling_chains)
    * [`compute_weight_fraction_of_soluble_material()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_weight_fraction_of_soluble_material)
    * [`compute_weight_fraction_of_soluble_material_from_weight_fractions()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.compute_weight_fraction_of_soluble_material_from_weight_fractions)
    * [`predict_gelation_point()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.predict_gelation_point)
    * [`predict_maximum_p()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.predict_maximum_p)
    * [`predict_number_density_of_junction_points()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.predict_number_density_of_junction_points)
    * [`predict_number_density_of_network_strands()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.predict_number_density_of_network_strands)
    * [`predict_p_from_w_sol()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.predict_p_from_w_sol)
    * [`predict_shear_modulus()`](pylimer_tools.calc.html.md#pylimer_tools.calc.miller_macosko_theory.predict_shear_modulus)
  * [pylimer_tools.calc.stoichiometric_relationships module](pylimer_tools.calc.html.md#module-pylimer_tools.calc.stoichiometric_relationships)
    * [`StrandFractions`](pylimer_tools.calc.html.md#pylimer_tools.calc.stoichiometric_relationships.StrandFractions)
      * [`StrandFractions.bifunctional`](pylimer_tools.calc.html.md#pylimer_tools.calc.stoichiometric_relationships.StrandFractions.bifunctional)
      * [`StrandFractions.monofunctional`](pylimer_tools.calc.html.md#pylimer_tools.calc.stoichiometric_relationships.StrandFractions.monofunctional)
    * [`compute_number_fractions()`](pylimer_tools.calc.html.md#pylimer_tools.calc.stoichiometric_relationships.compute_number_fractions)
    * [`compute_strand_number_density()`](pylimer_tools.calc.html.md#pylimer_tools.calc.stoichiometric_relationships.compute_strand_number_density)
    * [`compute_weight_fractions()`](pylimer_tools.calc.html.md#pylimer_tools.calc.stoichiometric_relationships.compute_weight_fractions)
  * [pylimer_tools.calc.structure_analysis module](pylimer_tools.calc.html.md#module-pylimer_tools.calc.structure_analysis)
    * [`compute_crosslinker_conversion()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_crosslinker_conversion)
    * [`compute_effective_crosslinker_functionalities()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_effective_crosslinker_functionalities)
    * [`compute_effective_crosslinker_functionality()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_effective_crosslinker_functionality)
    * [`compute_end_to_end_vectors()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_end_to_end_vectors)
    * [`compute_extent_of_reaction()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_extent_of_reaction)
    * [`compute_fraction_of_bifunctional_reactive_sites()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_fraction_of_bifunctional_reactive_sites)
    * [`compute_mean_end_to_end_distances()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_mean_end_to_end_distances)
    * [`compute_mean_end_to_end_vectors()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_mean_end_to_end_vectors)
    * [`compute_stoichiometric_imbalance()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_stoichiometric_imbalance)
    * [`compute_weight_fractions()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.compute_weight_fractions)
    * [`count_strands_by_functionality()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.count_strands_by_functionality)
    * [`determine_chain_functionality_per_type()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.determine_chain_functionality_per_type)
    * [`measure_lower_bound_weight_fraction_of_soluble_material()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.measure_lower_bound_weight_fraction_of_soluble_material)
    * [`measure_weight_fraction_of_backbone()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_backbone)
    * [`measure_weight_fraction_of_dangling_chains()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_dangling_chains)
    * [`measure_weight_fraction_of_soluble_material()`](pylimer_tools.calc.html.md#pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_soluble_material)
  * [Module contents](pylimer_tools.calc.html.md#module-pylimer_tools.calc)
* [pylimer_tools.io package](pylimer_tools.io.html.md)
  * [Submodules](pylimer_tools.io.html.md#submodules)
  * [pylimer_tools.io.bead_spring_parameter_provider module](pylimer_tools.io.html.md#module-pylimer_tools.io.bead_spring_parameter_provider)
    * [`ParameterType`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.ParameterType)
      * [`ParameterType.GAUSSIAN`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.ParameterType.GAUSSIAN)
      * [`ParameterType.KG_LJ`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.ParameterType.KG_LJ)
      * [`ParameterType.KUHN`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.ParameterType.KUHN)
    * [`Parameters`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters)
      * [`Parameters.get()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get)
      * [`Parameters.get_base_distance_units()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get_base_distance_units)
      * [`Parameters.get_bead_density()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get_bead_density)
      * [`Parameters.get_entanglement_density()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get_entanglement_density)
      * [`Parameters.get_fb_stress_conversion()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get_fb_stress_conversion)
      * [`Parameters.get_gamma_conversion_factor()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get_gamma_conversion_factor)
      * [`Parameters.get_kappa()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get_kappa)
      * [`Parameters.get_name()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get_name)
      * [`Parameters.get_sampling_cutoff()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get_sampling_cutoff)
      * [`Parameters.get_unit_registry()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get_unit_registry)
    * [`assemble_gaussian_parameters_from_kuhn()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.assemble_gaussian_parameters_from_kuhn)
    * [`get_gaussian_parameters_for_polymer()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.get_gaussian_parameters_for_polymer)
    * [`get_kg_lj_parameters_for_polymer()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.get_kg_lj_parameters_for_polymer)
    * [`get_kuhn_parameters_for_polymer()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.get_kuhn_parameters_for_polymer)
    * [`get_parameters_for_polymer()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.get_parameters_for_polymer)
    * [`get_supported_polymer_names()`](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.get_supported_polymer_names)
  * [pylimer_tools.io.extract_thermo_data module](pylimer_tools.io.html.md#module-pylimer_tools.io.extract_thermo_data)
    * [`detect_headers()`](pylimer_tools.io.html.md#pylimer_tools.io.extract_thermo_data.detect_headers)
    * [`extract_thermo_params()`](pylimer_tools.io.html.md#pylimer_tools.io.extract_thermo_data.extract_thermo_params)
    * [`get_thermo_cache_name_suffix()`](pylimer_tools.io.html.md#pylimer_tools.io.extract_thermo_data.get_thermo_cache_name_suffix)
    * [`read_multi_section_separated_value_file()`](pylimer_tools.io.html.md#pylimer_tools.io.extract_thermo_data.read_multi_section_separated_value_file)
    * [`read_one_group()`](pylimer_tools.io.html.md#pylimer_tools.io.extract_thermo_data.read_one_group)
  * [pylimer_tools.io.polymer_data module](pylimer_tools.io.html.md#module-pylimer_tools.io.polymer_data)
    * [`PolymerData`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerData)
      * [`PolymerData.__getattr__()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerData.__getattr__)
      * [`PolymerData.__getitem__()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerData.__getitem__)
      * [`PolymerData.get()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerData.get)
      * [`PolymerData.to_dict()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerData.to_dict)
    * [`PolymerDataFrame`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame)
      * [`PolymerDataFrame.__getitem__()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.__getitem__)
      * [`PolymerDataFrame.__len__()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.__len__)
      * [`PolymerDataFrame.__repr__()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.__repr__)
      * [`PolymerDataFrame.columns`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.columns)
      * [`PolymerDataFrame.head()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.head)
      * [`PolymerDataFrame.index`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.index)
      * [`PolymerDataFrame.iterrows()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.iterrows)
      * [`PolymerDataFrame.itertuples()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.itertuples)
      * [`PolymerDataFrame.query()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.query)
      * [`PolymerDataFrame.shape`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.shape)
      * [`PolymerDataFrame.tail()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.tail)
      * [`PolymerDataFrame.unique()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.PolymerDataFrame.unique)
    * [`get_available_polymers()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.get_available_polymers)
    * [`get_polymer_by_name()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.get_polymer_by_name)
    * [`load_everaers_et_al_data()`](pylimer_tools.io.html.md#pylimer_tools.io.polymer_data.load_everaers_et_al_data)
  * [pylimer_tools.io.read_pylimer_tools_output_file module](pylimer_tools.io.html.md#module-pylimer_tools.io.read_pylimer_tools_output_file)
    * [`read_avg_file()`](pylimer_tools.io.html.md#pylimer_tools.io.read_pylimer_tools_output_file.read_avg_file)
  * [pylimer_tools.io.read_lammps_output_file module](pylimer_tools.io.html.md#module-pylimer_tools.io.read_lammps_output_file)
    * [`read_averages_file()`](pylimer_tools.io.html.md#pylimer_tools.io.read_lammps_output_file.read_averages_file)
    * [`read_correlation_file()`](pylimer_tools.io.html.md#pylimer_tools.io.read_lammps_output_file.read_correlation_file)
    * [`read_data_file()`](pylimer_tools.io.html.md#pylimer_tools.io.read_lammps_output_file.read_data_file)
    * [`read_dump_file()`](pylimer_tools.io.html.md#pylimer_tools.io.read_lammps_output_file.read_dump_file)
    * [`read_histogram_file()`](pylimer_tools.io.html.md#pylimer_tools.io.read_lammps_output_file.read_histogram_file)
    * [`read_log_file()`](pylimer_tools.io.html.md#pylimer_tools.io.read_lammps_output_file.read_log_file)
    * [`read_sectioned_averages_file()`](pylimer_tools.io.html.md#pylimer_tools.io.read_lammps_output_file.read_sectioned_averages_file)
  * [pylimer_tools.io.unit_styles module](pylimer_tools.io.html.md#module-pylimer_tools.io.unit_styles)
    * [`UnitStyle`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyle)
      * [`UnitStyle.__getattr__()`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyle.__getattr__)
      * [`UnitStyle.get_base_unit_of()`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyle.get_base_unit_of)
      * [`UnitStyle.get_underlying_unit_registry()`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyle.get_underlying_unit_registry)
    * [`UnitStyleFactory`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleFactory)
      * [`UnitStyleFactory.get_available_polymers()`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleFactory.get_available_polymers)
      * [`UnitStyleFactory.get_everaers_et_al_data()`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleFactory.get_everaers_et_al_data)
      * [`UnitStyleFactory.get_unit_registry()`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleFactory.get_unit_registry)
      * [`UnitStyleFactory.get_unit_style()`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleFactory.get_unit_style)
    * [`UnitStyleType`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleType)
      * [`UnitStyleType.LJ`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleType.LJ)
      * [`UnitStyleType.METAL`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleType.METAL)
      * [`UnitStyleType.NANO`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleType.NANO)
      * [`UnitStyleType.REAL`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleType.REAL)
      * [`UnitStyleType.SI`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.UnitStyleType.SI)
    * [`parse_unit_style_type()`](pylimer_tools.io.html.md#pylimer_tools.io.unit_styles.parse_unit_style_type)
  * [Module contents](pylimer_tools.io.html.md#module-pylimer_tools.io)
* [pylimer_tools.utils package](pylimer_tools.utils.html.md)
  * [Submodules](pylimer_tools.utils.html.md#submodules)
  * [pylimer_tools.utils.cache_utility module](pylimer_tools.utils.html.md#module-pylimer_tools.utils.cache_utility)
    * [`CacheEntry`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.CacheEntry)
      * [`CacheEntry.load()`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.CacheEntry.load)
      * [`CacheEntry.store()`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.CacheEntry.store)
    * [`FileFingerprint`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.FileFingerprint)
      * [`FileFingerprint.is_current()`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.FileFingerprint.is_current)
      * [`FileFingerprint.states`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.FileFingerprint.states)
      * [`FileFingerprint.taken_at_ns`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.FileFingerprint.taken_at_ns)
    * [`do_cache()`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.do_cache)
    * [`get_cache_file_name()`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.get_cache_file_name)
    * [`get_file_fingerprint()`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.get_file_fingerprint)
    * [`load_cache()`](pylimer_tools.utils.html.md#pylimer_tools.utils.cache_utility.load_cache)
  * [pylimer_tools.utils.data_utility module](pylimer_tools.utils.html.md#module-pylimer_tools.utils.data_utility)
    * [`apply_to_numeric_ignore_compat()`](pylimer_tools.utils.html.md#pylimer_tools.utils.data_utility.apply_to_numeric_ignore_compat)
    * [`get_tail()`](pylimer_tools.utils.html.md#pylimer_tools.utils.data_utility.get_tail)
    * [`unify_data_stepsizes()`](pylimer_tools.utils.html.md#pylimer_tools.utils.data_utility.unify_data_stepsizes)
  * [pylimer_tools.utils.optimize_dataframe module](pylimer_tools.utils.html.md#module-pylimer_tools.utils.optimize_dataframe)
    * [`reduce_mem_usage()`](pylimer_tools.utils.html.md#pylimer_tools.utils.optimize_dataframe.reduce_mem_usage)
  * [pylimer_tools.utils.unit_utility module](pylimer_tools.utils.html.md#module-pylimer_tools.utils.unit_utility)
    * [`convert_to_registry()`](pylimer_tools.utils.html.md#pylimer_tools.utils.unit_utility.convert_to_registry)
    * [`validate_quantity()`](pylimer_tools.utils.html.md#pylimer_tools.utils.unit_utility.validate_quantity)
  * [Module contents](pylimer_tools.utils.html.md#module-contents)

## Submodules

## pylimer_tools.analyse_networks module

### Analyse Networks

This script provides a command-line interface (CLI) to analyze polymer networks
generated by LAMMPS simulations. It reads structure files, computes various
properties of the networks, and outputs statistics such as bond lengths,
end-to-end distances, and stoichiometric imbalances.

## pylimer_tools.basic_lammps_structure_stats module

## pylimer_tools.displace_randomly module

## pylimer_tools.generate_network module

### Generate MC Network

Uses an MC procedure to generate a crosslinked polymer network.

### *class* pylimer_tools.generate_network.NetworkGenerationConfig(target_p: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, target_wsol: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, n_chains_crosslinkers: [int](https://docs.python.org/3/builtins/functions.html#int) = 0, target_f: [int](https://docs.python.org/3/builtins/functions.html#int) | [float](https://docs.python.org/3/builtins/functions.html#float) = 4, n_solvent_chains: [int](https://docs.python.org/3/builtins/functions.html#int) = 0, n_beads_per_solvent_chain: [int](https://docs.python.org/3/builtins/functions.html#int) = 0, n_chains_1: [int](https://docs.python.org/3/builtins/functions.html#int) = 1000, n_beads_per_chain_1: [int](https://docs.python.org/3/builtins/functions.html#int) = 0, n_chains_2: [int](https://docs.python.org/3/builtins/functions.html#int) = 0, n_beads_per_chain_2: [int](https://docs.python.org/3/builtins/functions.html#int) = 0, n_mono_chains: [int](https://docs.python.org/3/builtins/functions.html#int) = 0, n_mono_beads_per_chain: [int](https://docs.python.org/3/builtins/functions.html#int) = 0, n_beads_per_xlink: [int](https://docs.python.org/3/builtins/functions.html#int) = 1, remove_wsol: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, functionalize_discrete: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, disable_primary_loops: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, disable_secondary_loops: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, z_score_std_mult: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None) = 3.0, seed: [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, relax_crosslinks: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Configuration parameters for Monte Carlo polymer network generation.

#### disable_primary_loops *: [bool](https://docs.python.org/3/builtins/functions.html#bool)* *= False*

#### disable_secondary_loops *: [bool](https://docs.python.org/3/builtins/functions.html#bool)* *= False*

#### functionalize_discrete *: [bool](https://docs.python.org/3/builtins/functions.html#bool)* *= False*

#### n_beads_per_chain_1 *: [int](https://docs.python.org/3/builtins/functions.html#int)* *= 0*

#### n_beads_per_chain_2 *: [int](https://docs.python.org/3/builtins/functions.html#int)* *= 0*

#### n_beads_per_solvent_chain *: [int](https://docs.python.org/3/builtins/functions.html#int)* *= 0*

#### n_beads_per_xlink *: [int](https://docs.python.org/3/builtins/functions.html#int)* *= 1*

#### n_chains_1 *: [int](https://docs.python.org/3/builtins/functions.html#int)* *= 1000*

#### n_chains_2 *: [int](https://docs.python.org/3/builtins/functions.html#int)* *= 0*

#### n_chains_crosslinkers *: [int](https://docs.python.org/3/builtins/functions.html#int)* *= 0*

#### n_mono_beads_per_chain *: [int](https://docs.python.org/3/builtins/functions.html#int)* *= 0*

#### n_mono_chains *: [int](https://docs.python.org/3/builtins/functions.html#int)* *= 0*

#### n_solvent_chains *: [int](https://docs.python.org/3/builtins/functions.html#int)* *= 0*

#### relax_crosslinks *: [bool](https://docs.python.org/3/builtins/functions.html#bool)* *= False*

#### remove_wsol *: [bool](https://docs.python.org/3/builtins/functions.html#bool)* *= False*

#### seed *: [int](https://docs.python.org/3/builtins/functions.html#int) | [None](https://docs.python.org/3/builtins/constants.html#None)* *= None*

#### target_f *: [int](https://docs.python.org/3/builtins/functions.html#int) | [float](https://docs.python.org/3/builtins/functions.html#float)* *= 4*

#### target_p *: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None)* *= None*

#### target_wsol *: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None)* *= None*

#### *property* total_beads *: [int](https://docs.python.org/3/builtins/functions.html#int)*

The number of beads of the system, before any removal.

#### validate() → [None](https://docs.python.org/3/builtins/constants.html#None)

Validate all configuration invariants.

* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If any parameter violates physical or algorithmic invariants.

#### z_score_std_mult *: [float](https://docs.python.org/3/builtins/functions.html#float) | [None](https://docs.python.org/3/builtins/constants.html#None)* *= 3.0*

### pylimer_tools.generate_network.generate_structure(params: [Parameters](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters), config: [NetworkGenerationConfig](#pylimer_tools.generate_network.NetworkGenerationConfig) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, \*\*kwargs: [Any](https://docs.python.org/3/library/typing.html#typing.Any)) → [Universe](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)

Generate a universe with the given network generation parameter choices.

Pass either a [`NetworkGenerationConfig`](#pylimer_tools.generate_network.NetworkGenerationConfig) via `config` or individual
configuration fields as keyword arguments (not both).

### pylimer_tools.generate_network.is_active_network(params: [Parameters](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters), config: [NetworkGenerationConfig](#pylimer_tools.generate_network.NetworkGenerationConfig) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, \*\*kwargs: [Any](https://docs.python.org/3/library/typing.html#typing.Any)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the given network generation parameter choices may result in a network that
has a modulus > 0.

Pass either a [`NetworkGenerationConfig`](#pylimer_tools.generate_network.NetworkGenerationConfig) via `config` or individual
configuration fields as keyword arguments (not both).

### pylimer_tools.generate_network.prepare_structure_generation(params: [Parameters](pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters), config: [NetworkGenerationConfig](#pylimer_tools.generate_network.NetworkGenerationConfig) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, \*\*kwargs: [Any](https://docs.python.org/3/library/typing.html#typing.Any)) → [MCUniverseGenerator](api/pylimer_tools_cpp.MCUniverseGenerator.html.md#pylimer_tools_cpp.MCUniverseGenerator)

Set up an MC generator and link the network according to the parameters.

The generator produces Gaussian bond statistics: only $<b^2>$ is taken
from params, the mean bond length follows as
$\sqrt{8 <b^2> / (3 \pi)}$. A warning is issued if that differs
by more than 10% from the $<b>$ of params, as is the case for the
KG_LJ and KUHN parameter types.

Pass either a [`NetworkGenerationConfig`](#pylimer_tools.generate_network.NetworkGenerationConfig) via `config` or individual
configuration fields as keyword arguments (not both).

### pylimer_tools.generate_network.print_with_time(message: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [None](https://docs.python.org/3/builtins/constants.html#None)

## Module contents

The pylimer_tools package is the non-compiled part of this library.
While the two packages (pylimer_tools and pylimer_tools_cpp) do interact and don’t work standalone,
this distinction is nonetheless useful for the structure and functionality of the library,
as well as to simplify the compilation process.

In this Python part of the library,
various submodules offer functions that abstract the pylimer_tools_cpp library further,
that builds a bridge to other Python libraries, such as pandas,
or offer functionality that does not need to be as optimized for performance.
