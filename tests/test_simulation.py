import unittest

import numpy as np

from Simulation import GillespieEngine, ModelParser


class ZeroDraw:
    def exponential(self):
        return 1.0

    def random(self):
        return 0.0


class EngineTests(unittest.TestCase):
    def setUp(self):
        self.parser = ModelParser()

    def engine(self, equations, initial, **options):
        reactions = [self.parser.parse_equation(equation, rate) for equation, rate in equations]
        return GillespieEngine(self.parser, reactions, initial, **options)

    def test_higher_order_uses_combinations_and_stops_below_stoichiometry(self):
        engine = self.engine([("2A + A -> B", 2)], {"A": 5}, rng=ZeroDraw())
        self.assertEqual(engine.calculate_propensities(engine.state).tolist(), [20])
        times, states = engine.simulate(max_time=10)
        self.assertEqual(times.tolist(), [0, 0.05])
        self.assertEqual(states.tolist(), [[5, 0], [2, 1]])

    def test_dimer_propensity_handles_large_integer_populations(self):
        count = 2**33
        engine = self.engine([("2A -> B", 1)], {"A": count})
        self.assertEqual(engine.calculate_propensities(engine.state)[0], float(count * (count - 1) // 2))

    def test_zero_draw_skips_disabled_reaction_and_preserves_populations(self):
        engine = self.engine([("A -> B", 0), ("A -> C", 1)], {"A": 1}, rng=ZeroDraw())
        times, states = engine.simulate(max_time=2)
        self.assertEqual(times.tolist(), [0, 1])
        self.assertEqual(states.tolist(), [[1, 0, 0], [0, 0, 1]])
        self.assertEqual(engine.state.tolist(), [1, 0, 0])

    def test_given_seed_replays_the_same_path(self):
        reactions = [self.parser.parse_equation("A -> B", 1)]
        engines = [
            GillespieEngine(self.parser, reactions, {"A": 20}, rng=np.random.default_rng(42))
            for _ in range(2)
        ]
        first, second = [engine.simulate(4) for engine in engines]
        np.testing.assert_array_equal(first[0], second[0])
        np.testing.assert_array_equal(first[1], second[1])
        np.testing.assert_array_equal(first[1].sum(axis=1), np.full(len(first[0]), 20))

    def test_invalid_reaction_does_not_change_species_map(self):
        for equation, rate in [("A", 1), ("A -> B -> C", 1), ("A -> B + ", 1),
                               ("0A -> B", 1), ("A -> B", -1), ("A -> B", float("nan"))]:
            with self.subTest(equation=equation, rate=rate):
                with self.assertRaises(ValueError):
                    self.parser.parse_equation(equation, rate)
                self.assertEqual(self.parser.species_indices, {})

    def test_noninteger_or_negative_initial_counts_and_invalid_duration(self):
        with self.assertRaises(TypeError):
            self.engine([("A -> B", 1)], {"A": 1.5})
        with self.assertRaises(ValueError):
            self.engine([("A -> B", 1)], {"A": -1})
        engine = self.engine([("A -> B", 1)], {"A": 2})
        for time in (-1, float("inf"), float("nan")):
            with self.assertRaises(ValueError):
                engine.simulate(time)

    def test_reports_population_overflow(self):
        engine = self.engine([("None -> A", 1)], {"A": np.iinfo(np.int64).max}, rng=ZeroDraw())
        with self.assertRaisesRegex(OverflowError, "molecule count"):
            engine.simulate(2)


if __name__ == "__main__":
    unittest.main()
