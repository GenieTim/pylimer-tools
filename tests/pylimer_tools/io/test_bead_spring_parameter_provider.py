#!/usr/bin/env python

import unittest

from pint import UnitRegistry

from pylimer_tools.io.bead_spring_parameter_provider import (
    ParameterType,
    Parameters,
    get_parameters_for_polymer,
    get_supported_polymer_names,
)


class TestBeadSpringParameterProvider(unittest.TestCase):
    def test_different_parameter_types_returned_without_issue(self):
        """Test that different parameter types are returned without errors."""
        polymer_names = get_supported_polymer_names()
        self.assertGreater(len(polymer_names), 0)

        # Use the first polymer for testing
        polymer_name = polymer_names[0]

        # Test all parameter types
        gaussian_params = get_parameters_for_polymer(
            polymer_name, ParameterType.GAUSSIAN
        )
        kg_lj_params = get_parameters_for_polymer(polymer_name, ParameterType.KG_LJ)
        kuhn_params = get_parameters_for_polymer(polymer_name, ParameterType.KUHN)

        # Assert they are all Parameters objects
        self.assertIsNotNone(gaussian_params)
        self.assertIsInstance(gaussian_params, Parameters)
        self.assertIsNotNone(kg_lj_params)
        self.assertIsInstance(kg_lj_params, Parameters)
        self.assertIsNotNone(kuhn_params)
        self.assertIsInstance(kuhn_params, Parameters)

    def test_parameter_types_are_different(self):
        """Test that parameters from different types are different."""
        polymer_names = get_supported_polymer_names()
        polymer_name = polymer_names[0]

        gaussian_params = get_parameters_for_polymer(
            polymer_name, ParameterType.GAUSSIAN
        )
        kg_lj_params = get_parameters_for_polymer(polymer_name, ParameterType.KG_LJ)
        kuhn_params = get_parameters_for_polymer(polymer_name, ParameterType.KUHN)

        # Compare some key values that should differ
        # For example, distance_units should be different
        gaussian_distance = gaussian_params.get("distance_units").to("nm").magnitude
        kg_lj_distance = kg_lj_params.get("distance_units").to("nm").magnitude
        kuhn_distance = kuhn_params.get("distance_units").to("nm").magnitude

        # At least one pair should be different
        distances = [gaussian_distance, kg_lj_distance, kuhn_distance]
        self.assertGreater(len(set(distances)), 1)

        # Check names are different
        names = [
            gaussian_params.get_name(),
            kg_lj_params.get_name(),
            kuhn_params.get_name(),
        ]
        self.assertEqual(len(set(names)), 3)  # All unique

    def test_lengths_convert_to_distance_units(self) -> None:
        """Test that `.to(distance_units)` accounts for the size of the unit."""
        for polymer_name in ("PDMS", "cis-PI"):
            for parameter_type in ParameterType:
                with self.subTest(polymer=polymer_name, type=parameter_type):
                    params = get_parameters_for_polymer(polymer_name, parameter_type)
                    unit = params.get("distance_units")
                    unit_in_nm = unit.to("nm").magnitude
                    self.assertAlmostEqual(
                        params.get("<b>").to(unit).magnitude,
                        params.get("<b>").to("nm").magnitude / unit_in_nm,
                    )
                    for name in ("<b^2>", "R02"):
                        self.assertAlmostEqual(
                            params.get(name).to(unit**2).magnitude,
                            params.get(name).to("nm^2").magnitude / unit_in_nm**2,
                        )
                    density_per_nm3 = (
                        (params.get("Ge") / (params.get("kb") * params.get("T")))
                        .to("nm^-3")
                        .magnitude
                    )
                    self.assertAlmostEqual(
                        params.get_entanglement_density(),
                        density_per_nm3 * unit_in_nm**3,
                    )

    def test_kg_lj_parameters_are_in_lj_units(self) -> None:
        """Test the KG_LJ parameters of PDMS against values in units of sigma."""
        params = get_parameters_for_polymer("PDMS", ParameterType.KG_LJ)
        sigma = params.get("distance_units")
        self.assertAlmostEqual(sigma.to("nm").magnitude, 0.616364, places=5)
        self.assertAlmostEqual(params.get("<b>").to(sigma).magnitude, 0.975)
        self.assertAlmostEqual(
            params.get("R02").to(sigma**2).magnitude, 1.788949, places=5
        )
        self.assertAlmostEqual(params.get_bead_density(), 0.849326, places=5)
        self.assertAlmostEqual(params.get_entanglement_density(), 0.0142283, places=6)

    def test_rejects_distance_units_with_other_magnitude(self) -> None:
        """Test that a length is rejected as unit, as `.to()` would ignore its size."""
        params = get_parameters_for_polymer("PDMS", ParameterType.GAUSSIAN)
        ureg = params.get_unit_registry()
        with self.assertRaisesRegex(ValueError, "distance_units"):
            Parameters({**params.data, "distance_units": 0.6 * ureg.nanometer}, ureg)

    def test_dynamic_methods_work(self):
        """Test that dynamic methods like get_characteristic_ratio() work."""
        polymer_names = get_supported_polymer_names()
        polymer_name = polymer_names[0]

        params = get_parameters_for_polymer(polymer_name, ParameterType.GAUSSIAN)

        # Test dynamic method for characteristic ratio
        c_inf_direct = params.get("characteristic_ratio")
        c_inf_dynamic = params.get_characteristic_ratio()
        c_inf_alias = params.get("C_inf")
        self.assertEqual(c_inf_direct, c_inf_dynamic)
        self.assertEqual(c_inf_direct, c_inf_alias)

        # Test another dynamic method
        mw_direct = params.get("Mw")
        mw_dynamic = params.get_Mw()
        self.assertEqual(mw_direct, mw_dynamic)

        # Test temperature
        t_direct = params.get("T")
        t_dynamic = params.get_T()
        self.assertEqual(t_direct, t_dynamic)

    def test_parameters_optional_c_inf_and_no_mutation(self):
        """Test that Parameters handles optional C_inf without mutating caller dict."""
        ureg = UnitRegistry()
        raw_data = {
            "Mw": 100.0 * ureg("g/mol"),
            "<b>": 1.0 * ureg("nm"),
            "<b^2>": 1.0 * ureg("nm^2"),
            "rho": 1.0 * ureg("g/cm^3"),
        }
        original_keys = set(raw_data.keys())
        params = Parameters(raw_data, ureg, name="test")
        self.assertEqual(set(raw_data.keys()), original_keys)
        self.assertEqual(params.get("C_inf").magnitude, 1.0)
        self.assertTrue(params.get("C_inf").check(""))
        self.assertEqual(params.get("R02"), raw_data["<b^2>"])
        self.assertIn("kb", params.data)


if __name__ == "__main__":
    unittest.main()
