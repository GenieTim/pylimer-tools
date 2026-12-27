"""
Reproduce the computations of the original publications on the Miller-Macosko theory.

The equations are transcribed independently of the implementation. Where the publications contain
misprints, the corrected equation is used, see also docs/miller_macosko_theory.rst.
"""

import math
import unittest

import numpy as np
from pint import UnitRegistry
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from pylimer_tools.calc import miller_macosko_generalizations as general
from pylimer_tools.calc import miller_macosko_theory as mmt
from pylimer_tools.calc.miller_macosko_generalizations import ReactiveSpecies
from pylimer_tools.calc.stoichiometric_relationships import (
    compute_strand_number_density,
    compute_weight_fractions,
)
from pylimer_tools_cpp import Universe


def _simulate_random_mixture(
    a_species: list[ReactiveSpecies],
    b_species: list[ReactiveSpecies],
    p: float,
    scale: int,
    rng: np.random.Generator,
) -> tuple[float, float, float]:
    """
    Pair sites at random, without any reference to the Miller-Macosko theory.

    :return: The soluble fraction, M_n and M_w of everything but the largest molecule
        (of all molecules, if the largest one is less than 2% of the mass)
    """
    a_f = np.concatenate(
        [np.full(int(s.amount * scale), s.functionality) for s in a_species]
    )
    b_f = np.concatenate(
        [np.full(int(s.amount * scale), s.functionality) for s in b_species]
    )
    mass = np.concatenate(
        [
            np.full(int(s.amount * scale), float(s.molar_mass))
            for s in [*a_species, *b_species]
        ]
    )
    a_sites = rng.permutation(np.repeat(np.arange(len(a_f)), a_f))
    b_sites = rng.permutation(np.repeat(np.arange(len(b_f)), b_f)) + len(a_f)
    n_bonds = round(p * len(a_sites))
    n = len(mass)
    _, labels = connected_components(
        coo_matrix(
            (np.ones(n_bonds), (a_sites[:n_bonds], b_sites[:n_bonds])), shape=(n, n)
        ),
        directed=False,
    )
    molecules = np.bincount(labels, weights=mass)
    gel = int(np.argmax(molecules))
    w_sol = 1.0 - molecules[gel] / mass.sum()
    if w_sol < 0.98:
        molecules = np.delete(molecules, gel)
    return (
        w_sol,
        float(molecules.mean()),
        float((molecules**2).sum() / molecules.sum()),
    )


class TestMacoskoMiller1976(unittest.TestCase):
    """macosko_new_1976"""

    def test_homopolymerization(self) -> None:
        # Eq. 9: M_w = M (1 + p) / (1 - p (f - 1)), and M_n = M / (1 - f p / 2).
        # Every A-A bond is a massless, completely reacted B_2.
        for f in (3, 4, 6):
            for p in (0.05, 0.5 / (f - 1), 0.95 / (f - 1)):
                averages = general.compute_average_molar_masses(
                    [ReactiveSpecies(f, 1.0, 100.0)],
                    [ReactiveSpecies(2, p * f / 2)],
                    p,
                )
                self.assertAlmostEqual(
                    averages.weight_average / (100 * (1 + p) / (1 - p * (f - 1))), 1
                )
                self.assertAlmostEqual(
                    averages.number_average / (100 / (1 - f * p / 2)), 1
                )

    def test_unreacted_and_linear(self) -> None:
        a, b = [ReactiveSpecies(2, 1.0, 50.0)], [ReactiveSpecies(2, 1.0, 50.0)]
        self.assertEqual(general.compute_average_molar_masses(a, b, 0.0), (50.0, 50.0))
        # Flory's linear step growth: X_n = 1 / (1 - p), X_w = (1 + p) / (1 - p)
        m_n, m_w = general.compute_average_molar_masses(a, b, 0.8)
        self.assertAlmostEqual(m_n, 250.0)
        self.assertAlmostEqual(m_w, 450.0)
        self.assertEqual(general.predict_mixture_gelation_point(a, b), 1.0)

    def test_gelation_point(self) -> None:
        # Eq. 41
        for r, f, b2 in [(1.0, 4, 1.0), (1.5, 4, 0.7), (0.8, 3, 0.9), (2.0, 3, 0.8)]:
            a = [ReactiveSpecies(f, r / f)]
            b = [ReactiveSpecies(2, b2 / 2), ReactiveSpecies(1, 1 - b2)]
            p_gel = general.predict_mixture_gelation_point(a, b)
            expected = mmt.predict_gelation_point(r, f, b2)
            if math.isinf(expected):
                self.assertEqual(p_gel, expected)
                continue
            self.assertAlmostEqual(p_gel, expected, places=12)
            with self.assertRaises(ValueError):
                general.compute_average_molar_masses(a, b, p_gel)
        with self.assertRaises(ValueError):
            mmt.predict_gelation_point(1.0, 4, 1.2)

    def test_against_random_mixtures(self) -> None:
        rng = np.random.default_rng(1976)
        for a, b, p in [
            (
                [ReactiveSpecies(4, 3, 300.0)],
                [ReactiveSpecies(2, 4, 1000.0), ReactiveSpecies(1, 2, 600.0)],
                0.4,
            ),
            (
                [
                    ReactiveSpecies(3, 2, 150.0),
                    ReactiveSpecies(2, 3, 500.0),
                    ReactiveSpecies(1, 1, 80.0),
                ],
                [
                    ReactiveSpecies(2, 3, 1000.0),
                    ReactiveSpecies(3, 1, 200.0),
                    ReactiveSpecies(1, 2, 300.0),
                ],
                0.5,
            ),
        ]:
            m_n, m_w = general.compute_average_molar_masses(a, b, p)
            _, m_n_mc, m_w_mc = _simulate_random_mixture(a, b, p, 100000, rng)
            self.assertAlmostEqual(m_n_mc / m_n, 1.0, delta=0.005)
            self.assertAlmostEqual(m_w_mc / m_w, 1.0, delta=0.03)


class TestMillerMacosko1976(unittest.TestCase):
    """miller_new_1976a"""

    def test_homopolymerization(self) -> None:
        # Eqs. 8 and 9
        for f, p, expected in [
            (3, 0.8, (1 - 0.8) / 0.8),
            (4, 0.4, math.sqrt(1 / 0.4 - 0.75) - 0.5),
        ]:
            alpha, _ = mmt.compute_miller_macosko_probabilities(r=1 / p, p=p, f=f)
            self.assertAlmostEqual(alpha, expected, places=12)
            alpha, _ = general.compute_mixture_probabilities(
                [ReactiveSpecies(f, 1.0)], [ReactiveSpecies(2, p * f / 2)], p
            )
            self.assertAlmostEqual(alpha, expected, places=12)

    def test_mixture_of_crosslinkers(self) -> None:
        # Eq. 24, with the missing term -a3 / (2 a4)
        a4, a3, a2, a1, k = 0.4, 0.3, 0.2, 0.1, 0.9
        expected = (
            math.sqrt(a3**2 - a4 * (3 * a4 + 2 * a3 + 4 * a2 - 4 / k)) / (2 * a4)
            - 0.5
            - a3 / (2 * a4)
        )
        a = [ReactiveSpecies(f, x / f) for f, x in [(4, a4), (3, a3), (2, a2), (1, a1)]]
        b = [ReactiveSpecies(2, 0.5)]
        alpha, beta = general.compute_mixture_probabilities(a, b, math.sqrt(k))
        self.assertAlmostEqual(alpha, expected, places=12)
        # the recursion itself, Eq. 21
        p = math.sqrt(k)
        self.assertAlmostEqual(alpha, 1 - p + p * beta, places=12)
        self.assertAlmostEqual(
            beta, 1 - p + p * (a4 * alpha**3 + a3 * alpha**2 + a2 * alpha + a1)
        )

    def test_mixture_agrees_with_special_case(self) -> None:
        for f in (3, 4, 5, 8):
            for r in (0.6, 1.0, 1.7):
                for b2 in (1.0, 0.8):
                    p_gel = mmt.predict_gelation_point(r, f, b2)
                    p_max = min(1.0, 1 / r)
                    if math.isinf(p_gel):
                        continue
                    for x in (-0.1, 1e-6, 0.3, 0.9, 1.0):
                        p = p_gel + x * (p_max - p_gel)
                        a = [ReactiveSpecies(f, r / f)]
                        b = [ReactiveSpecies(2, b2 / 2), ReactiveSpecies(1, 1 - b2)]
                        np.testing.assert_allclose(
                            general.compute_mixture_probabilities(a, b, p),
                            mmt.compute_miller_macosko_probabilities(r, p, f, b2),
                            atol=1e-9,
                        )

    def test_vulcanization(self) -> None:
        # Eqs. 28 to 30, and Eq. 40 with the sign corrected
        x_n0, rho = 1000.0, 0.002
        y = rho * (x_n0 - 1)
        alpha, beta = mmt.compute_miller_macosko_probabilities(r=y / (1 + y), p=1, f=4)
        self.assertAlmostEqual(alpha, 0.366314, places=6)
        self.assertAlmostEqual(alpha, beta, places=12)
        w_sol = mmt.compute_weight_fraction_of_soluble_material(
            crosslinker_type=2,
            functionality_per_type={1: 2, 2: 4},
            weight_fractions={1: 1 - rho, 2: rho},
            r=y / (1 + y),
            p=1,
        )
        self.assertAlmostEqual(w_sol, alpha**2 * (1 + rho * (alpha**2 - 1)), places=12)

    def test_effective_strands(self) -> None:
        # Eqs. 49 and 51: the junction modulus is (nu - mu) kT
        kwargs = {
            "functionality_per_type": {1: 2, 2: 4},
            "r": 1.0,
            "p": 0.9,
            "crosslinker_number_density": 1.0,
        }
        nu = mmt.predict_number_density_of_network_strands(**kwargs)
        mu = mmt.predict_number_density_of_junction_points(**kwargs)
        self.assertAlmostEqual(nu, 1.5 * 0.407520 + 2 * 0.417627, places=5)
        self.assertAlmostEqual(nu - mu, 0.5 * 0.407520 + 0.417627, places=5)


class TestMillerMacosko1978(unittest.TestCase):
    """miller_average_1978"""

    def test_reduces_to_equal_reactivity(self) -> None:
        for r, p, f in [(1.0, 0.8, 3), (0.7, 0.95, 4), (1.4, 1 / 1.4, 5), (1, 0.3, 4)]:
            res = general.compute_unequal_reactivity_probabilities(r, p, f, 1.0)
            alpha, beta = mmt.compute_miller_macosko_probabilities(r, p, f)
            np.testing.assert_allclose(
                res, (r * p, r * p, alpha, beta, beta), atol=1e-11
            )
            self.assertAlmostEqual(
                general.predict_gelation_point_with_unequal_reactivity(r, f, 1.0),
                mmt.predict_gelation_point(r, f),
                places=12,
            )

    def test_recursion_and_soluble_fraction(self) -> None:
        # f, r, rho, p, q1, q2, alpha, W_sol with M_A = 1000, M_B = 174
        for f, r, rho, p, q1, q2, alpha, w_sol in [
            (3, 1.0, 7.0, 0.8, 0.998407, 0.601593, 0.664905, 0.294027),
            (4, 1.2, 3.0, 0.65, 0.943568, 0.616432, 0.645911, 0.173321),
            (4, 0.8, 7.0, 0.9, 0.985607, 0.454393, 0.517988, 0.078102),
        ]:
            res = general.compute_unequal_reactivity_probabilities(r, p, f, rho)
            np.testing.assert_allclose(res[:3], (q1, q2, alpha), atol=1e-6)
            self.assertAlmostEqual((res.q_fast + res.q_slow) / 2, r * p, places=12)
            self.assertAlmostEqual(1 - res.q_fast, (1 - res.q_slow) ** rho, places=12)
            # a reacted A site is bound to a fast end with probability q1 / (q1 + q2)
            x_fast = res.q_fast / (res.q_fast + res.q_slow)
            self.assertAlmostEqual(
                res.p_f_a_out,
                1
                - p
                + p * (x_fast * res.p_f_b_out_slow + (1 - x_fast) * res.p_f_b_out_fast),
                places=12,
            )
            mass_a, mass_b = 1000 * r / f, 174 / 2
            self.assertAlmostEqual(
                (
                    mass_a * res.p_f_a_out**f
                    + mass_b * res.p_f_b_out_fast * res.p_f_b_out_slow
                )
                / (mass_a + mass_b),
                w_sol,
                places=5,
            )

    def test_gelation_point(self) -> None:
        # p. 659: 3/4 for f = 3, r = 1 and very different reactivities; printed as 0.75 for rho = 7
        gel = general.predict_gelation_point_with_unequal_reactivity
        self.assertAlmostEqual(gel(1.0, 3, 7.0), 0.75, delta=0.005)
        self.assertAlmostEqual(gel(1.0, 3, 1e4), 0.75, places=6)
        self.assertEqual(gel(3.0, 3, 2.0), math.inf)
        for r, f, rho in [(1.0, 3, 7.0), (1.3, 4, 3.0), (2.0, 3, 5.0)]:
            p_gel = gel(r, f, rho)
            self.assertAlmostEqual(
                general.compute_unequal_reactivity_probabilities(
                    r, p_gel * (1 - 1e-9), f, rho
                ).p_f_a_out,
                1.0,
            )
            if p_gel < 1 / r:
                self.assertLess(
                    general.compute_unequal_reactivity_probabilities(
                        r, p_gel * (1 + 1e-6), f, rho
                    ).p_f_a_out,
                    1.0,
                )

    def test_gelation_close_to_full_conversion(self) -> None:
        for f in (3, 4, 5):
            for distance in (1e-14, 1e-12, 1e-9, 1e-6):
                r = (f - 1) * (1 - distance)
                for ratio in (1.0, 1.0 + 1e-9):
                    with self.subTest(f=f, distance=distance, ratio=ratio):
                        self.assertAlmostEqual(
                            general.predict_gelation_point_with_unequal_reactivity(
                                r, f, ratio
                            ),
                            mmt.predict_gelation_point(r, f),
                        )

    def test_invalid_ratio(self) -> None:
        for rho in (0.5, math.nan, math.inf):
            with self.assertRaises(ValueError):
                general.compute_unequal_reactivity_probabilities(1.0, 0.8, 3, rho)


class TestMillerVallesMacosko1979(unittest.TestCase):
    """miller_calculation_1979"""

    a = [ReactiveSpecies(3, 2.0, 329.0)]
    b = [ReactiveSpecies(2, 3.0, 11600.0)]

    def test_weight_average_example(self) -> None:
        # p. 275: 380000 is printed for Eq. 1.26 with polydisperse strands
        m_w = general.compute_average_molar_masses(
            [ReactiveSpecies(4, 1.0, 329.0)],
            [ReactiveSpecies(2, 2.0, 11600.0, 2.2 * 11600.0)],
            0.559,
        ).weight_average
        self.assertAlmostEqual(m_w / 380000, 1.0, delta=0.002)

    def test_gel_fractions(self) -> None:
        # silicone system of Fig. 6. The curves in the figure lack a factor p_B, see the docs.
        w_a = 658 / 35458
        for p, w_sol, w_pendant, w_elastic in [
            (0.8, 0.20481, 0.49611, 0.29907),
            (0.9, 0.02218, 0.25450, 0.72332),
        ]:
            kwargs = {
                "crosslinker_type": 2,
                "functionality_per_type": {1: 2, 2: 3},
                "weight_fractions": {1: 1 - w_a, 2: w_a},
                "r": 1.0,
                "p": p,
            }
            result = (
                mmt.compute_weight_fraction_of_soluble_material(**kwargs),
                mmt.compute_weight_fraction_of_dangling_chains(**kwargs),
                mmt.compute_weight_fraction_of_backbone(**kwargs),
            )
            np.testing.assert_allclose(
                result, (w_sol, w_pendant, w_elastic), atol=1.1e-5
            )
            self.assertAlmostEqual(sum(result), 1.0, places=12)
            self.assertAlmostEqual(
                general.compute_mixture_soluble_fraction(self.a, self.b, p), result[0]
            )

    def test_sol_composition(self) -> None:
        # Eqs. 5.27 and 5.28, Fig. 4
        p = 0.9
        sol = general.compute_sol_composition(self.a, self.b, p)
        k = p**2
        self.assertAlmostEqual(sol.p, (1 - 2 * k + p**3) / (1 - k), places=12)
        r_sol = general.compute_mixture_stoichiometric_imbalance(*sol[:2])
        self.assertAlmostEqual(
            r_sol * sol.p, (1 - k) ** 2 / (1 - 2 * k + p**3), places=12
        )
        m_w = general.compute_average_molar_masses(*sol).weight_average
        self.assertAlmostEqual(m_w, 26243, delta=1)
        # Eq. 5.18, for the homopolymerization of A_3
        sol = general.compute_sol_composition(
            [ReactiveSpecies(3, 1.0, 1.0)], [ReactiveSpecies(2, 1.5 * 0.7)], 0.7
        )
        self.assertAlmostEqual(
            general.compute_average_molar_masses(*sol).weight_average,
            (2 - 0.7) / (2 * 0.7 - 1),
        )

    def test_sol_against_random_mixture(self) -> None:
        rng = np.random.default_rng(1979)
        a = [ReactiveSpecies(4, 1, 100.0), ReactiveSpecies(3, 1, 150.0)]
        b = [ReactiveSpecies(2, 3, 1000.0), ReactiveSpecies(1, 1, 700.0)]
        w_sol, m_n, m_w = _simulate_random_mixture(a, b, 0.8, 100000, rng)
        self.assertAlmostEqual(
            general.compute_mixture_soluble_fraction(a, b, 0.8), w_sol, delta=0.005
        )
        averages = general.compute_average_molar_masses(
            *general.compute_sol_composition(a, b, 0.8)
        )
        self.assertAlmostEqual(m_n / averages.number_average, 1.0, delta=0.01)
        self.assertAlmostEqual(m_w / averages.weight_average, 1.0, delta=0.03)

    def test_small_sol(self) -> None:
        """The composition of the sol must stay consistent if there is hardly any."""
        for f in (3, 4, 5):
            for distance in (1e-9, 1e-6, 1e-3):
                for r in (1 - distance, 1 + distance):
                    with self.subTest(f=f, r=r):
                        a = [ReactiveSpecies(f, 2 * r / f, 10.0)]
                        b = [ReactiveSpecies(2, 1.0, 100.0)]
                        p = mmt.predict_maximum_p(r, f)
                        sol = general.compute_sol_composition(a, b, p)
                        averages = general.compute_average_molar_masses(*sol)
                        self.assertGreater(averages.number_average, 0.0)
                        self.assertGreaterEqual(
                            averages.weight_average, averages.number_average
                        )

    def test_no_sol(self) -> None:
        with self.assertRaises(ValueError):
            general.compute_sol_composition(self.a, self.b, 1.0)


class TestGusevSchwarz2022(unittest.TestCase):
    """gusev_molecular_2022"""

    def test_topological_factors(self) -> None:
        # Eqs. 18, 19, 22, and 23 with r = 1
        for f, p, gamma, p_el_squared, w_dangling in [
            (3, 0.85, 0.0779, 0.2757, 0.3991),
            (3, 0.95, 0.2366, 0.7771, 0.1147),
            (4, 0.90, 0.3107, 0.6365, 0.1908),
            (4, 0.98, 0.4604, 0.9221, 0.0393),
        ]:
            strands = {
                "functionality_per_type": {1: 2, 2: f},
                "crosslinker_number_density": 2 / f,
                "r": 1.0,
                "p": p,
            }
            nu = mmt.predict_number_density_of_network_strands(**strands)
            mu = mmt.predict_number_density_of_junction_points(**strands)
            self.assertAlmostEqual(nu - mu, gamma, places=4)
            beta = mmt.compute_miller_macosko_probabilities(1.0, p, f).p_f_b_out
            self.assertAlmostEqual(
                mmt.compute_trapping_factor(beta), p_el_squared, places=4
            )
            self.assertAlmostEqual(
                mmt.compute_weight_fraction_of_dangling_chains(
                    functionality_per_type={1: 2, 2: f},
                    weight_fractions={1: 1.0, 2: 0.0},
                    r=1.0,
                    p=p,
                ),
                w_dangling,
                places=4,
            )


class TestTsimouri2024(unittest.TestCase):
    """tsimouri_comparison_2024"""

    strands = {
        "crosslinker_type": 2,
        "functionality_per_type": {1: 2, 2: 4},
        "weight_fractions": {1: 1.0, 2: 0.0},
    }

    def test_modulus_from_soluble_fraction(self) -> None:
        # M_n = 7569 g/mol, r and W_sol from Table 1; Eqs. 2 to 4, see also Fig. 1b and 3
        ureg = UnitRegistry()
        t = 298 * ureg.kelvin
        nu = compute_strand_number_density(7569 * ureg("g/mol"), 0.97 * ureg("g/cm^3"))
        for r, w_sol, p_expected, g_junctions, g_entanglements in [
            (1.420, 0.1076, 0.600631, 0.024578, 0.052999),
            (1.226, 0.0431, 0.706563, 0.049923, 0.089126),
            (1.090, 0.0189, 0.812989, 0.077991, 0.119022),
        ]:
            p = mmt.predict_p_from_w_sol(w_sol, r=r, **self.strands)
            self.assertAlmostEqual(p, p_expected, places=5)
            kwargs = {
                "p": p,
                "r": r,
                "f": 4,
                "w_sol": w_sol,
                "ureg": ureg,
                "temperature": t,
                "xlink_concentration_0": r * nu / 2,
            }
            total = mmt.compute_extracted_modulus(g_e_1=0.207 * ureg.MPa, **kwargs)
            junctions = mmt.compute_extracted_modulus(g_e_1=0.0 * ureg.MPa, **kwargs)
            self.assertAlmostEqual(junctions.magnitude, g_junctions, places=5)
            self.assertAlmostEqual(
                (total - junctions).magnitude, g_entanglements, places=5
            )

    def test_soluble_fraction_below_minimum(self) -> None:
        # W_sol at p = 1 is 0.01826 for r = 0.867, more than what was measured
        with self.assertRaises(ValueError):
            mmt.predict_p_from_w_sol(0.0105, r=0.867, **self.strands)

    def test_trapping_factor_off_stoichiometry(self) -> None:
        # Eq. 14 with the prefactor 1 / p instead of the misprinted 1 / (r p)
        for r, p in [(0.867, 1.0), (0.867, 0.9), (1.42, 0.6)]:
            alpha, beta = mmt.compute_miller_macosko_probabilities(r, p, 4)
            self.assertAlmostEqual(
                mmt.compute_trapping_factor(beta), ((1 - alpha) / p) ** 4
            )
        self.assertAlmostEqual(
            mmt.compute_trapping_factor(
                mmt.compute_miller_macosko_probabilities(0.867, 1.0, 4).p_f_b_out
            ),
            0.559479,
            places=6,
        )


class TestParameterDefaults(unittest.TestCase):
    """Behaviour needed to use the functions without a network."""

    kwargs = {
        "crosslinker_type": 2,
        "weight_fractions": {1: 0.9, 2: 0.1},
        "functionality_per_type": {1: 2, 2: 4},
        "r": 1.0,
    }

    def test_b2_defaults_to_one(self) -> None:
        for function in (
            mmt.compute_weight_fraction_of_soluble_material,
            mmt.compute_weight_fraction_of_dangling_chains,
            mmt.compute_weight_fraction_of_backbone,
        ):
            self.assertEqual(
                function(p=0.9, **self.kwargs), function(p=0.9, b2=1.0, **self.kwargs)
            )
        self.assertAlmostEqual(
            mmt.predict_p_from_w_sol(0.02, **self.kwargs),
            mmt.predict_p_from_w_sol(0.02, b2=1.0, **self.kwargs),
        )
        g_e = 0.2 * UnitRegistry().MPa
        self.assertEqual(
            mmt.compute_entanglement_modulus(g_e, p=0.9, r=1.0, f=4),
            mmt.compute_entanglement_modulus(g_e, p=0.9, r=1.0, f=4, b2=1.0),
        )

    def test_b2_is_required_with_monofunctional_strands(self) -> None:
        kwargs = {
            **self.kwargs,
            "functionality_per_type": {1: 2, 2: 4, 3: 1},
            "weight_fractions": {1: 0.8, 2: 0.1, 3: 0.1},
        }
        with self.assertRaisesRegex(ValueError, "b2 must be specified"):
            mmt.compute_weight_fraction_of_soluble_material(p=0.9, **kwargs)

    def test_rounded_conversion(self) -> None:
        p = 1.0 + 2e-16 * 2
        self.assertGreater(p, 1.0)
        self.assertAlmostEqual(
            mmt.compute_weight_fraction_of_soluble_material(p=p, **self.kwargs), 0.0
        )
        with self.assertRaises(ValueError):
            mmt.compute_weight_fraction_of_soluble_material(p=1.01, **self.kwargs)

    def test_trapping_factor_with_monofunctional_strands(self) -> None:
        # T_e is the squared weight fraction of effective strands, whatever their kind
        ureg = UnitRegistry()
        b2, r, p = 0.8, 1.0, 0.95
        w_b2, w_b1 = compute_weight_fractions(
            10000 * ureg("g/mol"), 6000 * ureg("g/mol"), b2
        )
        beta = mmt.compute_miller_macosko_probabilities(r, p, 4, b2).p_f_b_out
        w_effective = mmt.compute_weight_fraction_of_backbone(
            crosslinker_type=2,
            functionality_per_type={1: 2, 2: 4, 3: 1},
            weight_fractions={1: w_b2, 2: 0.0, 3: w_b1},
            r=r,
            p=p,
            b2=b2,
        )
        t_e = mmt.compute_trapping_factor(beta, w_bifunctional=w_b2)
        self.assertAlmostEqual(t_e, w_effective**2)
        kwargs = {"p": p, "r": r, "f": 4, "b2": b2, "g_e_1": 0.2 * ureg.MPa}
        decomposition = mmt.compute_modulus_decomposition(
            ureg=ureg, nu=0.1 / ureg.nm**3, w_bifunctional=w_b2, **kwargs
        )
        self.assertAlmostEqual(decomposition.g_mmt_entanglement.magnitude, 0.2 * t_e)
        extracted = mmt.compute_extracted_modulus(
            w_sol=0.0,
            ureg=ureg,
            xlink_concentration_0=0.0 / ureg.nm**3,
            w_bifunctional=w_b2,
            **kwargs,
        )
        self.assertAlmostEqual(extracted.magnitude, 0.2 * t_e)

    def test_default_weight_fraction_of_bifunctional_strands(self) -> None:
        ureg = UnitRegistry()
        r, p, f, b2 = 1.0, 0.95, 4, 0.8
        g_e = 0.2 * ureg.MPa
        w_b2 = b2 / (2 - b2)  # equal molar masses
        beta = mmt.compute_miller_macosko_probabilities(r, p, f, b2).p_f_b_out
        expected = 0.2 * w_b2**2 * (1 - beta) ** 4
        kwargs = {"g_e_1": g_e, "p": p, "r": r, "f": f, "b2": b2}
        nu = 0.1 / ureg.nm**3
        self.assertAlmostEqual(
            mmt.compute_entanglement_modulus(**kwargs).magnitude, expected
        )
        self.assertAlmostEqual(
            mmt.compute_entanglement_modulus(g_e, beta=beta, b2=b2).magnitude, expected
        )
        decomposition = mmt.compute_modulus_decomposition(ureg=ureg, nu=nu, **kwargs)
        self.assertAlmostEqual(decomposition.g_mmt_entanglement.magnitude, expected)
        self.assertAlmostEqual(
            mmt.predict_shear_modulus(ureg=ureg, nu=nu, **kwargs).magnitude,
            decomposition.g_mmt_phantom.magnitude + expected,
        )
        extracted = mmt.compute_extracted_modulus(
            w_sol=0.0, ureg=ureg, xlink_concentration_0=0.0 / ureg.nm**3, **kwargs
        )
        self.assertAlmostEqual(extracted.magnitude, expected)
        self.assertAlmostEqual(
            mmt.compute_entanglement_modulus(w_bifunctional=1.0, **kwargs).magnitude,
            0.2 * (1 - beta) ** 4,
        )
        with self.assertRaises(ValueError):
            mmt.compute_entanglement_modulus(w_bifunctional=1.1, **kwargs)

    def test_weight_fraction_of_bifunctional_strands_from_network(self) -> None:
        # two A_4, three B_2 with 3 beads of mass 1, two B_1 with one bead of mass 2, and a solvent bead of mass 3
        net = Universe(10, 10, 10)
        ids = [1, 2, *range(10, 19), 20, 21, 30]
        zeros = [0] * len(ids)
        net.add_atoms(
            ids,
            [2, 2, *[1] * 9, 3, 3, 4],
            [float(i) for i in range(len(ids))],
            [0.0] * len(ids),
            [0.0] * len(ids),
            zeros,
            zeros,
            zeros,
        )
        net.add_bonds(
            [10, 11, 13, 14, 16, 17, 1, 12, 1, 15, 1, 18, 1, 2],
            [11, 12, 14, 15, 17, 18, 10, 2, 13, 2, 16, 2, 20, 21],
        )
        net.set_masses({1: 1.0, 2: 1.0, 3: 2.0, 4: 3.0})
        g_e = 0.2 * UnitRegistry().MPa
        # r = 8 / (6 + 2), p = 8 / 8, b2 = 6 / 8
        beta = mmt.compute_miller_macosko_probabilities(1.0, 1.0, 4, 0.75).p_f_b_out
        self.assertAlmostEqual(
            mmt.compute_entanglement_modulus(g_e, net, crosslinker_type=2).magnitude,
            0.2 * (9 / (9 + 4 + 3)) ** 2 * (1 - beta) ** 4,
        )

    def test_molar_masses_with_units(self) -> None:
        ureg = UnitRegistry()
        a = [ReactiveSpecies(4, 1.0, 0.3 * ureg("kg/mol"))]
        b = [ReactiveSpecies(2, 2.0, 1000.0 * ureg("g/mol"))]
        averages = general.compute_average_molar_masses(a, b, 0.4)
        self.assertAlmostEqual(
            averages.number_average.to("g/mol").magnitude, 1642.8571, places=3
        )
        self.assertAlmostEqual(
            averages.weight_average.to("g/mol").magnitude, 3364.8829, places=3
        )
        self.assertAlmostEqual(general.compute_mixture_soluble_fraction(a, b, 0.4), 1.0)

    def test_massless_species_with_units(self) -> None:
        ureg = UnitRegistry()
        massless = [ReactiveSpecies(2, 2.0)]
        plain = general.compute_average_molar_masses(
            [ReactiveSpecies(4, 1.0, 300.0)], massless, 0.4
        )
        with_units = general.compute_average_molar_masses(
            [ReactiveSpecies(4, 1.0, 300.0 * ureg("g/mol"))], massless, 0.4
        )
        for expected, actual in zip(plain, with_units):
            self.assertAlmostEqual(actual.to("g/mol").magnitude, expected)


if __name__ == "__main__":
    unittest.main()
