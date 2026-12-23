#!/usr/bin/env python
import unittest

from pylimer_tools_cpp import (
    BackTrackStatus,
    Box,
    LinearMaxDistanceProvider,
    MCUniverseGenerator,
    PositionDistribution,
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


if __name__ == "__main__":
    unittest.main()
