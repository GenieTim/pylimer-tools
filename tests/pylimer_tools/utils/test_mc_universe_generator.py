#!/usr/bin/env python
import pickle
import unittest

from pylimer_tools_cpp import (
    BackTrackStatus,
    Box,
    ChainEquilibrationMode,
    EntanglementMode,
    LinearMaxDistanceProvider,
    MCUniverseGenerator,
    PositionDistribution,
    StrandCategory,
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


if __name__ == "__main__":
    unittest.main()
