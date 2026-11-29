import contextlib
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from Simulation import GillespieEngine, ModelParser, SimulationAnalyzer, main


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


class SummaryTests(unittest.TestCase):
    def test_time_weighted_statistics_include_the_final_holding_interval(self):
        parser = ModelParser()
        parser.parse_equation("None -> A", 1)
        analyzer = SimulationAnalyzer(parser, np.array([0, 1, 3]), np.array([[0], [4], [0]]))
        stats = analyzer.calculate_time_weighted_statistics("A", 5)
        self.assertAlmostEqual(stats["mean"], 8 / 5)
        self.assertAlmostEqual(stats["variance"], 96 / 25)
        self.assertAlmostEqual(stats["fano_factor"], 12 / 5)
        self.assertAlmostEqual(analyzer.calculate_statistics("A")["mean"], 4 / 3)

    def test_time_weighted_statistics_for_a_constant_path(self):
        parser = ModelParser()
        parser.parse_equation("None -> A", 0)
        analyzer = SimulationAnalyzer(parser, np.array([0]), np.array([[2]]))
        self.assertEqual(analyzer.calculate_time_weighted_statistics("A", 100),
                         {"mean": 2, "variance": 0, "fano_factor": 0})
        with self.assertRaises(ValueError):
            analyzer.calculate_time_weighted_statistics("A", 0)


class CommandTests(unittest.TestCase):
    def test_seeded_headless_run_writes_repeatable_csv_and_png(self):
        with TemporaryDirectory() as directory:
            output = Path(directory)
            receipt = output / "first.csv"
            picture = output / "plot.png"
            with contextlib.redirect_stdout(StringIO()) as summary:
                main(["--duration", "3", "--seed", "11", "--no-show",
                      "--csv", str(receipt), "--plot", str(picture)])
            self.assertIn("Time-weighted population statistics over [0, 3]", summary.getvalue())
            self.assertTrue(picture.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            second = output / "second.csv"
            with contextlib.redirect_stdout(StringIO()):
                main(["--duration", "3", "--seed", "11", "--no-show", "--csv", str(second)])
            self.assertEqual(receipt.read_bytes(), second.read_bytes())
            self.assertEqual(receipt.read_text().splitlines()[:2], ["time,mRNA,Protein", "0.0,0,0"])


if __name__ == "__main__":
    unittest.main()
