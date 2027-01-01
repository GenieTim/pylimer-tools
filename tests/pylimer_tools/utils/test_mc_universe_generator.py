#!/usr/bin/env python
import math
import pickle
import unittest

import numpy as np

from pylimer_tools_cpp import (
    BackTrackStatus,
    Box,
    ChainEquilibrationMode,
    EntanglementMode,
    LinearMaxDistanceProvider,
    MCUniverseGenerator,
    PositionDistribution,
    StrandCategory,
    ZScoreMaxDistanceProvider,
    do_random_walk,
)


class TestMCUniverseGeneratorBindings(unittest.TestCase):
    def test_construct_from_box(self) -> None:
        box = Box(0.0, 10.0, 0.0, 11.0, 0.0, 12.0, 1.0, 0.5, -0.5)
        generator = MCUniverseGenerator(box)
        generator.add_crosslinkers(
            5, position_distribution=PositionDistribution.BLUE_NOISE
        )
        self.assertEqual(generator.get_box().get_volume(), box.get_volume())
        self.assertEqual(generator.get_universe().get_nr_of_atoms(), 5)

    def test_config_max_distance_provider(self) -> None:
        def arms_link(provider: LinearMaxDistanceProvider) -> bool:
            generator = MCUniverseGenerator(20.0, 20.0, 20.0)
            generator.set_seed(1)
            generator.add_crosslinkers_at([1.0, 1.0, 1.0, 9.0, 1.0, 1.0])
            generator.add_strands(2, [5, 5])
            generator.link_strand_to(0, 0)
            generator.link_strand_to(1, 1)
            generator.config_max_distance_provider(provider)
            return generator.link_strand_to_strand()

        self.assertFalse(arms_link(LinearMaxDistanceProvider(0.5)))
        self.assertTrue(arms_link(LinearMaxDistanceProvider(1.0)))

    def test_backtracking_without_history_raises(self) -> None:
        generator = MCUniverseGenerator(10.0, 10.0, 10.0)
        generator.add_crosslinkers(5)
        generator.add_strands(5, [5] * 5)
        with self.assertRaises(ValueError):
            generator.link_strands_callback(
                lambda gen, remaining: BackTrackStatus.TRACK_BACKWARD
            )

    def test_random_walk_validates_bead_distances(self) -> None:
        with self.assertRaises(ValueError):
            do_random_walk(5, bead_distance=2.0, mean_squared_bead_distance=1.0)

    def test_chain_equilibration_mode_and_pickle(self) -> None:
        generator = MCUniverseGenerator(16.0, 16.0, 16.0)
        generator.set_seed(77)
        self.assertEqual(
            generator.get_chain_equilibration_mode(),
            ChainEquilibrationMode.METROPOLIS_MC,
        )
        generator.config_chain_equilibration_mode(ChainEquilibrationMode.EXACT_GAUSSIAN)
        self.assertEqual(
            generator.get_chain_equilibration_mode(),
            ChainEquilibrationMode.EXACT_GAUSSIAN,
        )
        generator.add_crosslinkers(
            20, position_distribution=PositionDistribution.BLUE_NOISE
        )
        generator.add_strands(40, [12] * 40)
        generator.add_solvent_chains(5, 10)
        generator.link_strands_to_conversion(0.8)

        restored = pickle.loads(pickle.dumps(generator))
        self.assertEqual(
            restored.get_chain_equilibration_mode(),
            ChainEquilibrationMode.EXACT_GAUSSIAN,
        )
        univ = restored.get_universe()
        stream_stats = restored.compute_bond_length_stats()
        univ_stats = univ.compute_bond_length_stats()
        self.assertEqual(stream_stats.nr_of_bonds, univ_stats.nr_of_bonds)
        self.assertAlmostEqual(
            stream_stats.mean_squared_bond_length,
            univ_stats.mean_squared_bond_length,
            places=10,
        )
        # Besides the solvent chains, strands without any linked end are free, too.
        # Their number depends on the standard library's random distributions.
        nr_of_free_chains = generator.compute_end_to_end_stats(
            StrandCategory.FREE_CHAIN
        ).nr_of_strands
        self.assertGreaterEqual(nr_of_free_chains, 5)
        self.assertEqual(
            restored.compute_end_to_end_stats(StrandCategory.FREE_CHAIN).nr_of_strands,
            nr_of_free_chains,
        )

    def test_link_strands_to_soluble_fraction(self) -> None:
        generator = MCUniverseGenerator(10.0, 10.0, 10.0)
        generator.set_seed(1234)
        generator.add_crosslinkers(30, 4, 2)
        generator.add_strands(60, [10] * 60)
        generator.link_strands_to_soluble_fraction(0.4)
        sim = generator.get_mehp_simulator(entanglement_mode=EntanglementMode.NONE)
        sim.run()
        self.assertLessEqual(sim.get_soluble_weight_fraction(), 0.45)

    def test_sample_entanglements_seed_reproducibility(self) -> None:
        def build(seed: int) -> MCUniverseGenerator:
            generator = MCUniverseGenerator(20.0, 20.0, 20.0)
            generator.set_seed(seed)
            generator.set_mean_squared_bead_distance(1.0)
            generator.config_nr_of_mc_steps(0)
            generator.add_crosslinkers(20, 4, 2)
            generator.add_strands(40, [20] * 40)
            generator.link_strands_to_conversion(0.9)
            return generator

        gen_a = build(4242)
        gen_b = build(4242)
        ents_a = gen_a.sample_entanglements(30, 3.0, 0.0, 1, 3.0)
        ents_b = gen_b.sample_entanglements(30, 3.0, 0.0, 1, 3.0)
        self.assertGreaterEqual(len(ents_a.strand_idx_1), 1)
        self.assertEqual(ents_a.strand_idx_1, ents_b.strand_idx_1)
        self.assertEqual(ents_a.strand_idx_2, ents_b.strand_idx_2)
        self.assertEqual(ents_a.bead_idx_1, ents_b.bead_idx_1)
        self.assertEqual(ents_a.bead_idx_2, ents_b.bead_idx_2)

    def test_zscore_max_distance_c_infinity_scaling(self) -> None:
        provider = ZScoreMaxDistanceProvider(3.0, 2.0)
        self.assertAlmostEqual(
            provider.get_max_distance(8.0), 3.0 * math.sqrt(16.0), places=12
        )
        self.assertAlmostEqual(
            provider.get_max_distance(8.0, c_infinity=9.0),
            3.0 * provider.get_max_distance(8.0),
            places=12,
        )
        with self.assertRaises(ValueError):
            provider.get_max_distance(8.0, c_infinity=0.0)

        gen_a = MCUniverseGenerator(40.0, 40.0, 40.0)
        gen_a.set_seed(99)
        gen_a.set_mean_squared_bead_distance(1.0)
        gen_a.use_zscore_max_distance(3.0, 1.0)
        gen_a.add_crosslinkers(30, 4, 2)
        gen_a.add_strands(60, [10] * 60)
        gen_a.link_strands_to_conversion(0.85, c_infinity=9.0)

        gen_b = MCUniverseGenerator(40.0, 40.0, 40.0)
        gen_b.set_seed(99)
        gen_b.set_mean_squared_bead_distance(1.0)
        # LinearMaxDistanceProvider ignores c_infinity; match ZScoreMaxDistanceProvider(3.0, 1.0)
        # evaluated at N = 10 + 1 = 11 bonds and c_infinity = 9.0.
        gen_b.use_linear_max_distance(3.0 * math.sqrt(9.0 * 1.0 / 11.0))
        gen_b.add_crosslinkers(30, 4, 2)
        gen_b.add_strands(60, [10] * 60)
        gen_b.link_strands_to_conversion(0.85, c_infinity=9.0)

        cu_a = gen_a.get_crosslinker_universe()
        cu_b = gen_b.get_crosslinker_universe()
        np.testing.assert_array_equal(cu_a.strand_from, cu_b.strand_from)
        np.testing.assert_array_equal(cu_a.strand_to, cu_b.strand_to)

    def test_link_strands_to_conversion_reaches_target_with_r_lt_1(self) -> None:
        generator = MCUniverseGenerator(30.0, 30.0, 30.0)
        generator.set_seed(7)
        generator.config_primary_loop_probability(0.0)
        generator.config_secondary_loop_probability(0.0)
        generator.add_crosslinkers(10, 4, 2)
        generator.add_strands(40, [10] * 40)
        generator.link_strands_to_conversion(1.0)
        self.assertAlmostEqual(
            generator.get_current_crosslinker_conversion(), 1.0, places=12
        )

    def test_link_to_soluble_fraction_with_excess_strands(self) -> None:
        # the 1200 crosslink sites are used up before the 1800 strand ends
        for target in (0.225, 0.197, 0.18):
            with self.subTest(target=target):
                generator = MCUniverseGenerator(16.0, 16.0, 16.0)
                generator.set_seed(1)
                generator.set_mean_squared_bead_distance(1.0)
                generator.use_zscore_max_distance(3.0, 1.0)
                generator.add_crosslinkers(300, 4, 2)
                generator.add_strands(900, [10] * 900)
                generator.link_strands_to_soluble_fraction(target)
                simulator = generator.get_mehp_simulator(
                    entanglement_mode=EntanglementMode.NONE
                )
                simulator.run()
                soluble_fraction = simulator.get_soluble_weight_fraction()
                self.assertLessEqual(soluble_fraction, target + 1e-9)
                self.assertGreater(soluble_fraction, target - 0.02)
                self.assertLess(generator.get_current_crosslinker_conversion(), 1.0)

    def test_add_methods_reject_invalid_chain_lengths(self) -> None:
        generator = MCUniverseGenerator(20.0, 20.0, 20.0)
        generator.set_seed(1)
        generator.add_crosslinkers(4, 4, 2)
        generator.add_strands(2, [5, 5])
        atoms_before = generator.get_nr_of_atoms()
        bonds_before = generator.get_nr_of_bonds()

        for call in (
            lambda: generator.add_solvent_chains(2, 0),
            lambda: generator.add_solvent_chains(2, -1),
            lambda: generator.add_monofunctional_strands(2, [5, 0]),
            lambda: generator.add_monofunctional_strands(2, [5, -1]),
            lambda: generator.add_strands(2, [5, -1]),
            lambda: generator.add_end_functionalized_strands(0, []),
            lambda: generator.add_end_functionalized_strands(2, [5, -1]),
            lambda: generator.add_randomly_functionalized_strands(2, [5, 0], 0.5),
            lambda: generator.add_regularly_spaced_functionalized_strands(2, [5, 0], 2),
        ):
            with self.assertRaises(ValueError):
                call()
            self.assertEqual(generator.get_nr_of_atoms(), atoms_before)
            self.assertEqual(generator.get_nr_of_bonds(), bonds_before)

    def test_remove_soluble_fraction_failure_preserves_state(self) -> None:
        generator = MCUniverseGenerator(30.0, 30.0, 30.0)
        generator.set_seed(123)
        generator.add_crosslinkers(4, 4, 2)
        generator.add_strands(2, [10, 10])
        generator.add_solvent_chains(3, 8)
        generator.link_strand_to(0, 0)
        generator.link_strand_to(0, 1)

        atoms_before = generator.get_nr_of_atoms()
        bonds_before = generator.get_nr_of_bonds()
        cu_before = generator.get_crosslinker_universe()
        with self.assertRaises(RuntimeError):
            generator.remove_soluble_fraction(True)
        self.assertEqual(generator.get_nr_of_atoms(), atoms_before)
        self.assertEqual(generator.get_nr_of_bonds(), bonds_before)
        self.assertEqual(
            len(generator.get_crosslinker_universe().strand_from),
            len(cu_before.strand_from),
        )
        self.assertEqual(
            len(generator.get_crosslinker_universe().xlink_types),
            len(cu_before.xlink_types),
        )


if __name__ == "__main__":
    unittest.main()
